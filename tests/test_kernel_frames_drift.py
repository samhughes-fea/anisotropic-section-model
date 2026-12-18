"""This package's frame constants and ply-angle map against the geometry kernel's frames.

``axes`` spells out the kernel's swapped order and its laminate frame E as constants of
its own, as the package may not import the kernel. These tests import the kernel (an
optional, test-only dependency) and fail if the two drift apart.
"""

import numpy as np
import pytest

frames = pytest.importorskip("implicit_geometry_kernel.frames")

from anisotropic_section_model import axes  # noqa: E402


def test_swapped_to_b_matches_the_kernel():
    assert np.array_equal(axes.SWAPPED_TO_B, frames.SWAPPED_TO_B_WRENCH)
    assert np.array_equal(axes.SWAPPED_TO_B[:3, :3], frames.SWAPPED_TO_B_VECTOR)
    assert np.array_equal(axes.SWAPPED_TO_B[3:, 3:], frames.SWAPPED_TO_B_PSEUDO)
    rng = np.random.default_rng(3)
    p = rng.normal(size=(5, 2))
    v = np.column_stack([p, np.zeros(5)])
    assert np.allclose(axes.point_from_swapped(p), frames.transform_vectors_swapped_to_B(v)[:, :2])


def test_ply_angle_map():
    assert axes.ply_angle_from_laminate_frame(30.0) == (30.0, False)
    assert axes.ply_angle_from_laminate_frame(30.0, -1.0) == (-30.0, True)
    with pytest.raises(ValueError):
        axes.ply_angle_from_laminate_frame(30.0, 0.0)


def test_wall_axes_are_the_kernels_laminate_frame():
    """On every partition of a blade, the kernel's E at each element centroid is this
    package's wall axes ``(x, s, n)`` of the nearest wall: ``e1 = x``, ``e2 = s``, ``e3 = n``,
    so ``ply_angle_from_laminate_frame`` is the identity on walls ``thin_walled_from_cut``
    builds."""
    kernel = pytest.importorskip("implicit_geometry_kernel")
    from implicit_geometry_kernel.mesh import shell_mesh
    from implicit_geometry_kernel.mesh.shell.frames import reference_frames
    from laminate_binding import by_kind

    from anisotropic_section_model.thin_walled import WallLaminate
    from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut
    from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

    glass = card_from_constants(39e9, 8.6e9, 3.8e9, 0.28, 3.8e9, 3.0e9)
    lams = by_kind(skin=WallLaminate([make_ply(glass, 0.5e-3)] * 6), web=WallLaminate([make_ply(glass, 0.5e-3)] * 4),
                   cap=WallLaminate([make_ply(glass, 0.5e-3)] * 16))
    stations = [kernel.Station(z, 1.0, kernel.Airfoil.naca4("0024"), twist=0.0, pitch_axis=0.3) for z in (0.0, 2.0)]
    geo = kernel.BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                               shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")
    gs = thin_walled_from_cut(geo.section_at(0.5), lams, origin="blade")
    sec = gs.section
    # wall axes in the kernel's Cartesian order: engine (y, z) is kernel (x, y), x is kernel z
    walls = []
    for w in sec.walls:
        a, b = sec.points[w.start], sec.points[w.end]
        s = (b - a) / np.linalg.norm(b - a)
        walls.append((a, b, np.array([s[0], s[1], 0.0]), np.array([-s[1], s[0], 0.0])))
    mesh = shell_mesh(geo, h=0.05, zs=[0.0, 1.0])
    nodes = np.asarray(mesh.nodes, float)
    checked = 0
    for partition in sorted(set(mesh.partition)):
        rf = reference_frames(mesh, geo, partition=partition, at="centroids")
        for e, F in zip(rf.element, rf.frame):
            c = nodes[list(mesh.elements[e])].mean(axis=0)[:2]

            def dist(w):
                a, b = w[0], w[1]
                t = np.clip(np.dot(c - a, b - a) / np.dot(b - a, b - a), 0.0, 1.0)
                return np.linalg.norm(c - (a + t * (b - a)))

            _, _, s, n = min(walls, key=dist)
            e1, e2, e3 = F  # rows (reference_frames stacks e1, e2, e3 along axis 1)
            assert np.allclose(e1, [0.0, 0.0, 1.0], atol=1e-9)
            alignment = float(np.sign(np.dot(e3, n)))
            assert alignment == 1.0, partition
            # the shell mesh follows the curved surface; the walls are its chords
            assert np.dot(e3, n) > 0.95 and np.dot(e2, s) > 0.95, partition
            theta, reverse = axes.ply_angle_from_laminate_frame(25.0, alignment)
            assert (theta, reverse) == (25.0, False)
            checked += 1
    assert checked > 50
