"""Skins that touch at the trailing edge, part, and touch again farther forward (``thin_walled.skin_contact``, TW-013, #567).

The section is a made-up one of one isotropic material, 0.6 m long. Its skins are 5 mm thick over the first 30 mm and 9 mm
from there. Their inner faces lie on the middle line over the first 20 mm, part, and lie on it again from 30 to 150 mm,
so nothing overlaps and the solid section can be meshed exactly.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model import SolidSection
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, WallMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _engine_section_derivative
from anisotropic_section_model.thin_walled.skin_contact import TouchingSkins, blunt_edges

E, NU = 70e9, 0.3
THIN, THICK = 0.005, 0.009
#: the upper skin's mid-line from the trailing edge forward, and half of the front wall
PATH = np.array([(0.0, THIN / 2), (0.02, THIN / 2), (0.03, THICK / 2), (0.15, THICK / 2), (0.6, 0.06), (0.6, 0.0)])


def laminates(thin=THIN, thick=THICK):
    return {1: WallLaminate.isotropic(E, NU, thin), 2: WallLaminate.isotropic(E, NU, thick)}


def section(cuts=(5, 4, 24, 30, 4), path=PATH, touching=True, backwards=False):
    """Walls on ``path`` and its mirror image, laminate 1 on the first two parts and on the base."""
    upper, laminate = [path[0]], []
    for i, n in enumerate(cuts):
        upper += [path[i] + (path[i + 1] - path[i]) * k / n for k in range(1, n + 1)]
        laminate += [1 if i < 2 else 2] * n
    ring = [*upper, *(p * [1, -1] for p in upper[-2::-1])]
    points = {i + 1: tuple(p) for i, p in enumerate(ring)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % len(ring) + 1, k) for i, k in enumerate([*laminate, *laminate[::-1], 1])]
    if backwards:
        walls = [MidlineWall(w.wall_id, w.end, w.start, w.laminate_id) for w in walls[::-1]]
    edges = blunt_edges(points, walls)
    assert edges == ((1, len(ring)),)
    return MidlineGeometry(points, walls, touching=TouchingSkins(edges) if touching else None)


def stretches(g, lam):
    """Where the skins touch, as intervals of the distance along the upper one."""
    at = np.concatenate([[0.0], np.cumsum([g.length(g.wall(i + 1)) for i in range(len(g.walls) // 2)])])
    out = []
    for c in g.touching.contacts(g, lam):
        k, along = (c.wall_a, c.along_a) if c.wall_a <= len(at) - 1 else (c.wall_b, c.along_b)
        along = along if g.wall(k).start == k else [1.0 - f for f in along]
        lo, hi = sorted(at[k - 1] + f * (at[k] - at[k - 1]) for f in along)
        if out and lo - out[-1][1] < 1e-7:
            out[-1][1] = hi
        else:
            out.append([lo, hi])
    return out


@pytest.mark.parametrize("cuts", [(1, 1, 1, 1, 1), (5, 4, 24, 30, 4), (3, 7, 2, 5, 1)])
@pytest.mark.parametrize("backwards", [False, True])
@pytest.mark.parametrize("extra", [0.0002, 0.0])
def test_both_stretches_are_found(cuts, backwards, extra):
    """Equations: skins ``extra`` thicker than the room they have touch until the slope ahead has opened by that much,
    ``(T cos a - room) / (2 sin a)`` along a slope ``a``, however they are cut into walls."""
    found = stretches(section(cuts, backwards=backwards), laminates(THIN + extra, THICK + extra))
    first, second = (np.arctan2(*(PATH[i + 1] - PATH[i])[::-1]) for i in (1, 3))
    step = 0.02 + np.linalg.norm(PATH[2] - PATH[1])

    def ahead(T, room, a):
        return max(T * np.cos(a) - room, 0.0) / (2.0 * np.sin(a))

    assert len(found) == 2
    assert found[0] == pytest.approx([0.0, 0.02 + ahead(THIN + extra, THIN, first)], abs=1e-7)
    assert found[1] == pytest.approx([step, step + 0.12 + ahead(THICK + extra, THICK, second)], abs=1e-7)


def test_skins_that_touch_only_farther_forward():
    """Skins apart at the base, with thicker ones ahead that touch: one stretch, not none."""
    path = PATH.copy()
    path[:2, 1] += 5e-4
    found = stretches(section(path=path), laminates())
    assert len(found) == 1 and found[0][0] == pytest.approx(0.02 + np.linalg.norm(path[2] - path[1]), abs=1e-6)


def test_the_stiffness_does_not_jump_where_the_skins_part():
    """Numerics: the base 0.02 mm higher or lower than two thin skins, ``GJ`` within 0.5 % (a jump of 5 % when only the first stretch counted)."""
    def torsion(shift):
        path = PATH.copy()
        path[:2, 1] += shift
        return 1.0 / ThinWalledSectionAnalysis(section(path=path), laminates()).flexibility[5, 5]

    assert torsion(2e-5) == pytest.approx(torsion(-2e-5), rel=5e-3)


def test_a_thin_nose_is_no_second_stretch():
    """Round the front of a section without webs the skins run on into each other, closer than they are thick."""
    x = np.linspace(0.0, 0.5 * np.pi, 9)
    nose = [(0.4 + 0.004 * np.sin(a), 0.004 * np.cos(a)) for a in x]
    path = np.array([(0.0, 0.002), (0.2, 0.012), *nose])
    ring = [*path, *(p * [1, -1] for p in path[-2::-1])]
    points = {i + 1: tuple(p) for i, p in enumerate(ring)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % len(ring) + 1, 1) for i in range(len(ring))]
    contacts = TouchingSkins(((1, len(ring)),)).contacts(MidlineGeometry(points, walls), {1: WallLaminate.isotropic(E, NU, 0.0085)})
    assert contacts and {min(c.wall_a, c.wall_b) for c in contacts} == {1}


def solid(size=0.008):
    """The section's own material in ``Q8`` elements: bands about the mid-lines, mitred, joined on the middle line where they touch."""
    d = np.diff(PATH, axis=0)
    d /= np.linalg.norm(d, axis=1)[:, None]
    n = np.column_stack([-d[:, 1], d[:, 0]])
    mitre = [n[0], *((a + b) / (1.0 + a @ b) for a, b in zip(n, n[1:])), n[-1]]
    rows = np.array([-THICK / 2, -THIN / 2, 0.0, THIN / 2, THICK / 2])
    nodes, index, elements = [], {}, []

    def node(p, side):
        p = np.array([p[0], side * p[1] if abs(p[1]) > 1e-9 else 0.0])
        key = tuple(np.round(p * 1e8).astype(int))
        if key not in index:
            index[key] = len(nodes)
            nodes.append(p)
        return index[key]

    for side in (1, -1):
        for i in range(len(d)):
            columns = int(np.ceil(np.linalg.norm(PATH[i + 1] - PATH[i]) / (size if i < 3 else 3.0 * size)))
            for k in range(columns):
                for lo, hi in zip(rows[:-1], rows[1:]) if i >= 2 else zip(rows[1:-2], rows[2:-1]):
                    corners = [(0, lo), (1, lo), (1, hi), (0, hi), (0.5, lo), (1, 0.5 * (lo + hi)), (0.5, hi), (0, 0.5 * (lo + hi))]
                    q = []
                    for f, o in corners:
                        u = (k + f) / columns
                        q.append(node((1.0 - u) * (PATH[i] + o * mitre[i]) + u * (PATH[i + 1] + o * mitre[i + 1]), side))
                    elements.append(np.array(q if side > 0 else [q[j] for j in (0, 3, 2, 1, 7, 6, 5, 4)]))
    m = len(elements)
    return SectionMesh(np.array(nodes), elements, ["Q8"] * m, [1] * m, [0.0] * m, [0.0] * m,
                       {1: SolidMaterial.isotropic(E=E, nu=NU, rho=1.0)}, 1)


def test_against_the_solid_section():
    """Numerics (TW-013): ``GJ`` within 2 % and the shear centre within 1 % of the length, as elsewhere for closed sections of
    thin walls with thick corners. Measured -1.2 % and 4 mm; with the first stretch alone -16 % and 49 mm."""
    s = SolidSection(solid())
    # the mesh first: its area is the bands' own, which the mitres keep
    half = sum(np.linalg.norm(b - a) * t for a, b, t in zip(PATH, PATH[1:], (THIN, THIN, THICK, THICK, THICK)))
    assert s.mass_matrix()[0, 0] == pytest.approx(2.0 * half, rel=2e-3)
    an = ThinWalledSectionAnalysis(section(), laminates())
    assert 1.0 / an.flexibility[5, 5] == pytest.approx(s.GJ_free, rel=0.02)
    assert max(np.abs(an.shear_centre)) == pytest.approx(max(np.abs(s.shear_centre)), abs=0.006)
    # the same walls, shear-deformable: measured -1.2 % and 4 mm
    walls = SolidSection(WallMesh.from_thin_walled(section(), laminates()))
    assert walls.GJ_free == pytest.approx(s.GJ_free, rel=0.02)
    assert max(np.abs(walls.shear_centre)) == pytest.approx(max(np.abs(s.shear_centre)), abs=0.006)


@pytest.mark.parametrize("laminate", [1, 2])
def test_the_thickness_derivative_follows_both_stretches(laminate):
    """Numerics: against the section built again with the ply 1e-4 of itself thicker and thinner. The central difference is good to 1e-6."""
    base, g = {1: THIN + 1e-4, 2: THICK + 1e-4}, section()
    h = 1e-4 * base[laminate]
    up, down = (ThinWalledSectionAnalysis(g, laminates(*(base[k] + (s * h if k == laminate else 0.0) for k in (1, 2)))).stiffness
                for s in (1, -1))
    want = (up - down) / (2.0 * h)
    an = ThinWalledSectionAnalysis(g, laminates(*base.values()))
    assert len(stretches(g, an.laminates)) == 2
    got = _engine_section_derivative(an, LayupParameter(laminate, 0, "thickness")).stiffness
    assert np.abs(got - want).max() < 1e-5 * np.abs(want).max()
