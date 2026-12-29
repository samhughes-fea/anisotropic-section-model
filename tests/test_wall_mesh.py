"""Shear-deformable walls on the solid engine's operators (``solid.WallMesh``, R2 section 3.12)."""

import warnings

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import (SectionJump, SectionMesh, SolidSectionAnalysis, WallMesh, corner_field,
                                             corner_sectors, delamination_release, drop_mesh, interface_length)
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

E_ALU, G_ALU = 70e9, 70e9 / 2.6
ALU = card_from_constants(E_ALU, E_ALU, G_ALU, 0.3, G_ALU, G_ALU, 2700.0)
CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
T = 4e-3
BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]
CHANNEL = [(0.1, -0.1), (0.0, -0.1), (0.0, 0.1), (0.1, 0.1)]


def lam(*plies):
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def loop(points, ids=(1,), closed=True):
    n = len(points)
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, ids[i % len(ids)])
                            for i in range(n if closed else n - 1)])


def walls(geo, laminates, **options):
    return SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates, **options))


def torsion(K):
    """Torque per twist rate with no other section force."""
    return 1.0 / np.linalg.inv(K)[5, 5]


CAS = {1: lam((CARBON, T, -20)), 3: lam((CARBON, T, 20)),
       2: lam((CARBON, T / 4, 20), (CARBON, T / 2, -20), (CARBON, T / 4, 20))}
SANDWICH = {1: lam((CARBON, 1e-3, 45), (FOAM, 20e-3, 0), (CARBON, 1e-3, 45))}


def test_a_wall_of_one_quadratic_element_does_not_lock_in_silence():
    """SM-031. A box racks by bending each wall with a curvature that changes sign between its
    corners. One quadratic element per wall can do that only by shearing through the wall, so
    the box's slowest decaying solution, its distortion, is lost: the mesh says so. Order 3,
    two elements per wall or walls drawn in two parts do not lock and are not named."""
    from anisotropic_section_model.solid import SectionSpectrum

    points = [(-0.6, -0.3), (0.6, -0.3), (0.6, 0.3), (-0.6, 0.3)]
    thin = {1: lam((ALU, 8e-3, 0))}

    def slowest(geo, **options):
        return SectionSpectrum(walls(geo, thin, **options), n_modes=2).modes[0].decay_length

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        right = slowest(loop(points), order=4, elements_along=2)
        assert slowest(loop(points), order=3) == pytest.approx(right, rel=1e-3)
        assert slowest(loop(points), order=2, elements_along=2) == pytest.approx(right, rel=0.08)
        halves = [p for a, b in zip(points, points[1:] + points[:1]) for p in (a, tuple(0.5 * (np.add(a, b))))]
        assert slowest(loop(halves), order=2) == pytest.approx(right, rel=0.08)
    # ring and warping stiffness of the racking shape by hand give 4.7 m
    assert right == pytest.approx(4.7, rel=0.02)
    with pytest.warns(UserWarning, match=r"walls 1, 2, 3, 4 are one quadratic element.*SM-031"):
        locked = slowest(loop(points), order=2)
    assert locked < 0.25 * right


def test_strip_in_torsion_converges_to_the_solid_strip():
    """A strip's twisting moment falls to zero at its free edges, over about a thickness: the
    exact rectangle has ``GJ = G b t^3 / 3 (1 - 0.630 t / b)`` (Timoshenko and Goodier)."""
    b = 0.1
    strip = MidlineGeometry({1: (-b / 2, 0.0), 2: (b / 2, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    one = {1: lam((ALU, T, 0))}
    exact = G_ALU * b * T ** 3 / 3.0 * (1.0 - 0.630 * T / b)
    assert torsion(walls(strip, one, elements_along=20).stiffness) == pytest.approx(exact, rel=2e-4)
    # Kirchhoff walls keep the whole of G b t^3 / 3
    assert torsion(ThinWalledSectionAnalysis(strip, one).stiffness) == pytest.approx(G_ALU * b * T ** 3 / 3.0, rel=1e-9)


@pytest.mark.parametrize("laminates", [{1: lam((ALU, T, 0))}, CAS, {1: lam((CARBON, T / 2, 0), (CARBON, T / 2, 90))}],
                         ids=["aluminium", "coupled", "unsymmetric"])
def test_closed_box_of_thin_plies_is_the_kirchhoff_box(laminates):
    """Walls 50 to 100 thicknesses wide shear little through the thickness."""
    geo = loop(BOX, sorted(laminates) if len(laminates) == 1 else (1, 2, 3, 2))
    new, old = walls(geo, laminates), ThinWalledSectionAnalysis(geo, laminates)
    scale = np.sqrt(np.outer(np.diag(old.stiffness), np.diag(old.stiffness)))
    assert np.abs(new.stiffness - old.stiffness).max() / 1.0 < 1e-3 * scale.max()
    assert np.abs((new.stiffness - old.stiffness) / scale).max() < 1e-3
    for key, value in old.mass_properties.items():
        assert new.mass_properties[key] == pytest.approx(value, rel=1e-12, abs=1e-12 * old.mass_properties["m"])
    Kn, Ko = new.benscoter_stiffness, old.benscoter_stiffness
    assert Kn[6, 6] == pytest.approx(Ko[6, 6], rel=2e-3)
    assert new.warping_inertia == pytest.approx(old.warping_inertia, rel=2e-3)
    assert np.allclose(new.shear_centre, old.shear_centre, atol=1e-5)
    assert np.allclose(new.tension_centre, old.tension_centre, atol=1e-5)


def test_one_element_per_wall_is_enough_on_a_closed_box():
    geo = loop(BOX)
    for laminates in ({1: lam((CARBON, T, 20))}, SANDWICH):
        K1, K4 = walls(geo, laminates).stiffness, walls(geo, laminates, elements_along=4).stiffness
        assert np.abs(K1 / K4 - 1.0)[np.diag_indices(6)].max() < 1e-4


def test_sandwich_box_follows_the_solid_section_where_kirchhoff_walls_cannot():
    """The core shears: Kirchhoff walls are 5 % stiff in torsion, these within 1.5 %. The other
    terms are 1 to 3.5 % under the solid's, whose 22 mm walls fill the corners of a 200 mm box."""
    geo = loop(BOX)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, SANDWICH, elements_along=24, rows_per_ply=2))
    new, old = walls(geo, SANDWICH), ThinWalledSectionAnalysis(geo, SANDWICH)
    ref = torsion(solid.stiffness)
    assert abs(torsion(old.stiffness) / ref - 1.0) > 0.04
    assert abs(torsion(new.stiffness) / ref - 1.0) < 0.015
    assert np.abs(np.diag(new.stiffness) / np.diag(solid.stiffness) - 1.0).max() < 0.04


def test_open_section_loses_twisting_moment_at_its_corners():
    """A listed limit (R2 section 6): a wall's normal is free to turn along the beam against
    the wall it meets, so each corner is a free edge to the walls' twisting moments and an
    open section's torsional stiffness is 1 to 2 % low. The solid corner carries them."""
    geo, one = loop(CHANNEL, closed=False), {1: lam((ALU, T, 0))}
    kirchhoff = torsion(ThinWalledSectionAnalysis(geo, one).stiffness)
    new = torsion(walls(geo, one, elements_along=12).stiffness)
    assert kirchhoff == pytest.approx(G_ALU * 0.4 * T ** 3 / 3.0, rel=1e-6)
    # six wall ends of 0.315 t each on a 0.4 m contour
    assert new / kirchhoff - 1.0 == pytest.approx(-6 * 0.315 * T / 0.4, abs=1.5e-3)


def test_ply_stresses_are_the_laminate_theory_ones():
    geo = loop(BOX, (1, 2, 3, 2))
    mesh = WallMesh.from_thin_walled(geo, CAS, elements_along=2)
    new, recovery = SolidSectionAnalysis(mesh), SaintVenantRecovery(ThinWalledSectionAnalysis(geo, CAS))
    worst = 0.0
    for k, force in enumerate([1e3, 1e2, 1e2, 1e3, 1e3, 1e2]):
        F = np.zeros(6)
        F[k] = force
        for i, w in enumerate(geo.walls):
            state = recovery.at(w.wall_id, 0.3 * geo.length(w), F)
            elements = [e for e, st in enumerate(mesh.stations) if st == 2 * i]          # 0.3 L is in the first
            peak = max(np.abs(p.stress_wall).max() for p in state.plies)
            for p in state.plies:
                lo, hi = mesh.heights[elements[p.ply]]
                eta = (p.n - 0.5 * (lo + hi)) / (0.5 * (hi - lo))
                got = new.stress_at(elements[p.ply], 0.2, eta, forces=F)
                assert (got.y, got.z) == pytest.approx(tuple(state.position + p.n * geo.normal(w)), abs=1e-12)
                worst = max(worst, np.abs(got.stress_wall[[0, 1, 5]] - p.stress_wall).max() / peak)
                assert got.stress_wall[2] == pytest.approx(0.0, abs=1e-9 * peak)        # sigma_nn
    assert worst < 5e-4


def test_stress_resultants_give_back_the_section_forces():
    mesh = WallMesh.from_thin_walled(loop(CHANNEL, closed=False),
                                     {1: lam(*[(CARBON, T / 4, a) for a in (30, -30, -30, 30)])}, elements_along=2)
    an = SolidSectionAnalysis(mesh)
    F = np.array([3e3, 2e2, -1e2, 5e2, -4e2, 3e1])
    got = np.zeros(6)
    for p, s in zip(an._points, an.point_stresses(forces=F)):
        sxx, txz, txy = s.stress[[0, 4, 5]] * p.weight
        got += [sxx, sxx * p.z, -sxx * p.y, txy, txz, txz * p.y - txy * p.z]
    assert got == pytest.approx(F, rel=1e-9, abs=1e-9 * np.abs(F).max())


def test_results_turn_with_the_section():
    a = np.deg2rad(37.0)
    Q = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    geo = loop(BOX, (1, 2, 3, 2))
    turned = loop([tuple(Q @ np.array(p)) for p in BOX], (1, 2, 3, 2))
    A, B = walls(geo, CAS), walls(turned, CAS)
    FA, FB = np.linalg.inv(A.stiffness), np.linalg.inv(B.stiffness)
    assert abs(B.stiffness[1, 1] / A.stiffness[1, 1] - 1.0) > 0.1                    # it did turn
    for block in ([0], [5], [1, 2], [3, 4]):
        assert FA[np.ix_(block, block)].trace() == pytest.approx(FB[np.ix_(block, block)].trace(), rel=1e-8)
    assert FA[0, 5] == pytest.approx(FB[0, 5], rel=1e-8)                              # extension-twist
    assert Q @ A.shear_centre == pytest.approx(B.shear_centre, abs=1e-8)


def test_a_wall_cut_in_two_is_the_same_wall():
    """Walls that run on in one line share no rotation about their normal."""
    whole = loop(CHANNEL, closed=False)
    points = {1: CHANNEL[0], 2: CHANNEL[1], 3: (0.0, 0.03), 4: CHANNEL[2], 5: CHANNEL[3]}
    cut = MidlineGeometry(points, [MidlineWall(i, i, i + 1, 1) for i in range(1, 5)])
    one = {1: lam((CARBON, T, 30))}
    A, B = walls(whole, one, elements_along=4, order=6), walls(cut, one, elements_along=4, order=6)
    # the two meshes resolve the edge layers at the corners differently
    assert np.abs(B.stiffness - A.stiffness).max() < 5e-5 * np.abs(A.stiffness).max()
    assert B.mesh.node_map().n_free == A.mesh.node_map().n_free + 5 * (4 * 6)


def test_section_contract_and_what_is_refused_by_name():
    geo = loop(BOX)
    an = walls(geo, SANDWICH)
    record = SectionAnalysis.from_solid(an)
    assert record.stiffness.shape == (6, 6) and record.benscoter_stiffness.shape == (8, 8)
    with pytest.raises(NotImplementedError, match="shear-deformable walls"):
        SolidCrossSectionModes(an)


def test_corners_and_jumps_are_refused_by_name():
    """SM-037: these need the plies meshed. Taking a ply off left the others with its height and thickness, so the
    release rate was wrong in silence; the rest stopped with a bare ``KeyError``."""
    an = walls(loop(BOX), SANDWICH)
    F = [1e3, 0, 0, 0, 0, 0]
    for call, name in ((lambda: drop_mesh(an.mesh, removed=[0]), "drop_mesh"),
                       (lambda: delamination_release(an, [0], F, width=0.4), "delamination_release"),
                       (lambda: interface_length(an.mesh, [0]), "interface_length"),
                       (lambda: corner_field(an, 0, F), "corner_field"),
                       (lambda: corner_sectors(an.mesh, 0), "corner_sectors"),
                       (lambda: SectionJump(an, an, node_map=np.arange(len(an.mesh.nodes))), "SectionJump")):
        with pytest.raises(NotImplementedError, match=f"{name}.*shear-deformable walls"):
            call()


def test_input_checks():
    geo = loop(BOX)
    with pytest.raises(ValueError, match="no laminate"):
        WallMesh.from_thin_walled(geo, {})
    with pytest.raises(ValueError, match="order"):
        WallMesh.from_thin_walled(geo, SANDWICH, order=1)
    apart = MidlineGeometry({1: (0, 0), 2: (0.1, 0), 3: (0, 0.1), 4: (0.1, 0.1)},
                            [MidlineWall(1, 1, 2, 1), MidlineWall(2, 3, 4, 1)])
    with pytest.raises(ValueError, match="one piece"):
        WallMesh.from_thin_walled(apart, SANDWICH)
