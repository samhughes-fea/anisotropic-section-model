"""Exit test of the shear-deformable walls (V15): what ``solid.WallMesh`` with straining corners and
walls that end at faces must do before it can replace the Kirchhoff walls as the thin-walled default.

The limits were set before the runs (V15). A check that fails is a strict expected failure that says
why, so that the entry must go once it passes. No default is changed here."""

import functools

import numpy as np
import pytest
import test_coverage_grid as grid
from test_wall_mesh_tapered import ALU, BOX, CELLS, MOVING, T300, WALLS, change, lam

from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.compare import named_stiffness
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
TERMS = ("EA", "EI_flap", "EI_edge", "GA_flap", "GA_edge", "GJ")
#: relative limits: inside U7's documented ones, and what a mesh of the walls' mid-lines can promise
LIMITS = {"EA": 0.01, "EI_flap": 0.01, "EI_edge": 0.01, "GA_flap": 0.03, "GA_edge": 0.03, "GJ": 0.03}
DECAY, MASS = 0.03, 0.01


# ------------------------------------------------------------------ every output on every geometry
@functools.lru_cache(maxsize=None)
def _walls(junctions):
    """A two-cell box with two laminates, in the grid's carbon."""
    card = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.5e9, 1500.0)
    laminates = {1: WallLaminate([make_ply(card, 2e-3, a) for a in (30, -30)]),
                 2: WallLaminate([make_ply(card, 3e-3, a) for a in (45, -45)])}
    geometry = MidlineGeometry(CELLS, [MidlineWall(i + 1, a, b, 2 if i == 6 else 1)
                                       for i, (a, b) in enumerate(WALLS[6])])
    return WallMesh.from_thin_walled(geometry, laminates, materials={card: grid.CARBON}, corners="straining",
                                     junctions=junctions, elements_along=1)


@functools.lru_cache(maxsize=None)
def _analysis(junctions, name):
    mesh = _walls(junctions)
    k, tapered, material = grid.GEOMETRIES[name]
    more = {}
    if material in ("steered", "both"):
        more["angle_rates"] = np.full(len(mesh.elements), 10.0)
    if material in ("graded", "both"):
        more["stiffness_rates"] = np.array([0.2 * mesh.element_stiffness(e) if mesh.plies[e][0] == 1
                                            else np.zeros((6, 6)) for e in range(len(mesh.elements))])
        more["loss_stiffness_rates"] = 0.01 * more["stiffness_rates"]
    if tapered:
        more["taper_rates"] = mesh.taper_rates(MOVING)
    return SolidSectionAnalysis(mesh, initial_curvature=k if any(k) else None, **more)


_GBT = ("solid GBT mode basis", "GBT matrices", "section contract with GBT")
_DECAYING = ("spectral mode basis", "section contract with a mode basis", "prestress geometric stiffness",
             "general prestress and Brazier terms", "spin softening and Coriolis",
             "cut-on frequencies and frequency limit")
#: sections that change along the beam, by their shape or their material
_CHANGING = tuple(g for g, (_, tapered, material) in grid.GEOMETRIES.items() if tapered or material)

_DAMPED = ("damping matrix", "thermal end zone", "beam mode basis", "section contract")

#: (output, geometry) -> why the walls refuse it
REFUSED = {**{(o, g): "decaying modes in a mode basis of walls that change along the beam" for g in _CHANGING for o in _DECAYING},
           **{(o, g): "GBT on shear-deformable walls" for g in grid.GEOMETRIES for o in _GBT},
           **{(o, g): "loss stiffness rates on walls" for g, (_, _t, material) in grid.GEOMETRIES.items()
              if material in ("graded", "both") for o in _DAMPED}}


@pytest.mark.parametrize("output", list(grid.OUTPUTS))
@pytest.mark.parametrize("geometry", [pytest.param(g, marks=pytest.mark.slow) if g in _CHANGING else g
                                      for g in grid.GEOMETRIES])
def test_every_output_on_every_geometry(monkeypatch, geometry, output):
    """Walls that change along the beam run to the section points here: they cannot end at faces yet
    (next test)."""
    analysis = _analysis("points" if geometry in _CHANGING else "faces", geometry)
    monkeypatch.setattr(grid, "MESH", analysis.mesh)
    reason = REFUSED.get((output, geometry))
    if reason is not None:
        with pytest.raises(NotImplementedError):
            grid.OUTPUTS[output](analysis)
        pytest.xfail(f"refused: {reason}")
    assert grid._finite(grid.OUTPUTS[output](analysis))


@pytest.mark.xfail(strict=True, raises=NotImplementedError, reason="walls that end at faces refuse any change along the beam")
@pytest.mark.parametrize("geometry", ["tapered", "steered", "graded"])
def test_walls_that_change_along_the_beam_end_at_faces(geometry):
    assert np.all(np.isfinite(_analysis("faces", geometry).stiffness))


# ----------------------------------------------------------------------- against the 2D mesh
def _geometry(points, ids, near=()):
    """``points``' box, each wall split at the distances ``near`` from its ends."""
    at, walls = dict(points), []
    for k, (a, b) in enumerate(WALLS[len(points)]):
        p, q = np.array(points[a]), np.array(points[b])
        length, chain = np.linalg.norm(q - p), [a]
        for d in (*near, *(length - x for x in near[::-1])):
            at[len(at) + 1] = tuple(p + d / length * (q - p))
            chain.append(len(at))
        for i, j in zip(chain, [*chain[1:], b]):
            walls.append(MidlineWall(len(walls) + 1, i, j, ids[k]))
    return MidlineGeometry(at, walls)


def _sandwich(core):
    return WallLaminate([make_ply(T300, 1e-3, 45), make_ply(FOAM, core, 0), make_ply(T300, 1e-3, 45)])


def _stack(t, *angles):
    return WallLaminate([make_ply(T300, t / len(angles), a) for a in angles])


_CAPS_AND_WEBS = (1, 1, 2, 1, 1, 2, 2)
#: points, laminate of each wall, laminates, thickest wall
SECTIONS = {
    "box, aluminium": (BOX, (1,) * 4, {1: lam(ALU, 0)}, 4e-3),
    "box, quasi-isotropic": (BOX, (1,) * 4, {1: lam(T300, 0, 45, -45, 90, 90, -45, 45, 0)}, 4e-3),
    "two cells, [20/-20]s": (CELLS, (1,) * 7, {1: lam(T300, 20, -20, -20, 20)}, 4e-3),
    "two cells, [45/-45]s": (CELLS, (1,) * 7, {1: lam(T300, 45, -45, -45, 45)}, 4e-3),
    "two cells, [30/-10]": (CELLS, (1,) * 7, {1: lam(T300, 30, -10)}, 4e-3),
    "two cells, 6 mm caps and 3 mm webs": (CELLS, _CAPS_AND_WEBS, {1: _stack(6e-3, 0, 45, -45, 0),
                                                                   2: _stack(3e-3, 45, -45, -45, 45)}, 6e-3),
    "two cells, sandwich": (CELLS, (1,) * 7, {1: _sandwich(10e-3)}, 12e-3),
}
#: section -> why it misses its limits, and the terms that do (V15)
MISSES = {
    "two cells, 6 mm caps and 3 mm webs": ("the web's and the caps' share of a thick corner", {"GA_flap"}),
    "two cells, sandwich": ("D6 SM-035: the law of a joint of sandwich walls",
                            {"GA_edge", "decay"}),
}


def compare(name):
    """Relative errors of the walls against the 2D mesh: the terms, the mass, and the worst of the
    six slowest decay rates."""
    points, ids, laminates, t = SECTIONS[name]
    near, along = ((3 * t, 8 * t), 6) if t < 0.01 else ((2.5 * t,), 12)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(_geometry(points, ids, near), laminates,
                                                              elements_along=along))
    assert not solid.mesh.ties
    walls = SolidSectionAnalysis(WallMesh.from_thin_walled(_geometry(points, ids), laminates, corners="straining",
                                                           junctions="faces", elements_along=2))
    got, ref = named_stiffness(walls), named_stiffness(solid)
    errors = {k: got[k] / ref[k] - 1.0 for k in TERMS}
    errors["mass"] = walls.mass_properties["m"] / solid.mass_properties["m"] - 1.0
    ours = np.array([m.lam for m in SectionSpectrum(walls, n_modes=10).modes])
    errors["decay"] = max(np.abs(ours - m.lam).min() / abs(m.lam) for m in SectionSpectrum(solid, n_modes=6).modes)
    return errors


@pytest.mark.parametrize("name", [n if n == "box, aluminium" else pytest.param(n, marks=pytest.mark.slow)
                                  for n in SECTIONS])
def test_walls_agree_with_the_2d_mesh(name):
    """The mass shows that the walls' ends were taken off (D6 TW-009)."""
    errors, limits = compare(name), {**LIMITS, "mass": MASS, "decay": DECAY}
    missed = {k for k, e in errors.items() if abs(e) > limits[k]}
    reason, expected = MISSES.get(name, ("", set()))
    assert missed == expected, {k: f"{100 * e:+.2f} %" for k, e in errors.items()}
    if expected:
        pytest.xfail(reason)


@pytest.mark.slow
@pytest.mark.xfail(strict=True, reason="6.5 % on a two-cell box of [45/-45]s walls")
def test_what_a_taper_does_to_a_two_cell_box():
    """The part of the stiffness that is odd in the taper, within 5 % of its largest term. One-cell boxes
    are in ``test_wall_mesh_tapered.py``."""
    ref, scale = change(CELLS, MOVING, lambda x: lam(T300, 45, -45, -45, 45), "solid")
    got = change(CELLS, MOVING, lambda x: lam(T300, 45, -45, -45, 45), "straining", scale)[0]
    assert np.abs(got - ref).max() < 0.05 * np.abs(ref).max()
