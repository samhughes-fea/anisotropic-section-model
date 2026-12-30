"""Webs that stand on foam with the glass beyond it (D6 TW-016): the warning names them, and them alone, and its number is right.

A made-up box, 1.0 m by 0.3 m between the mid-lines of its glass, with one web. ``far``: the web ends on the foam inside the caps;
otherwise the caps have none and it ends on their glass."""
import re
import warnings

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.junctions import foot_slip, webs_on_foam
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply


def iso(name, E, nu=0.3):
    G = E / (2.0 * (1.0 + nu))
    return card_from_constants(E, E, G, nu, G, G, 1000.0, name)


GLASS, FOAM = iso("glass", 26e9), iso("foam", 130e6)
WEB = [(GLASS, 5e-3), (FOAM, 20e-3), (GLASS, 5e-3)]


def skin(glass, foam=0.0, inner=0.0):
    """Glass whose mid-plane is on the line, foam inside it and glass inside that."""
    return WallLaminate([make_ply(m, t) for m, t in ((GLASS, glass), (FOAM, foam), (GLASS, inner)) if t], offset=0.5 * (foam + inner))


def box(far, pieces=1):
    """Anticlockwise from the lower left, so that a wall's ``+n`` is inwards; the web is drawn last, in ``pieces``."""
    x = (0.0, 0.25, 0.30, 1.0)
    points = {**{i + 1: (y, -0.15) for i, y in enumerate(x)}, **{i + 5: (y, 0.15) for i, y in enumerate(x[::-1])},
              **{8 + k: (0.30, -0.15 + 0.3 * k / pieces) for k in range(1, pieces)}}
    ids = [3, *range(9, 8 + pieces), 6]
    ends = [(1, 2, 1), (2, 3, 2), (3, 4, 2), (4, 5, 2), (5, 6, 2), (6, 7, 2), (7, 8, 1), (8, 1, 1), *((a, b, 3) for a, b in zip(ids, ids[1:]))]
    foam = 20e-3 * far
    laminates = {1: skin(1e-3, 5e-3 + foam), 2: skin(6e-3, foam), 3: WallLaminate([make_ply(m, t) for m, t in WEB])}
    return MidlineGeometry(points, [MidlineWall(i + 1, *e) for i, e in enumerate(ends)]), laminates


def torsion(an):
    return 1.0 / np.linalg.inv(an.stiffness)[5, 5]


def named(make):
    """``{wall: per cent}`` of the warning that ``make`` gives, and what it returns."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        out = make()
    texts = [str(w.message) for w in caught if "TW-016" in str(w.message)]
    assert len(texts) <= 1
    return {int(i): int(p) for i, p in re.findall(r"(\d+) \(about (\d+) %\)", texts[0])} if texts else {}, out


@pytest.mark.parametrize("junctions", ["points", "faces"])
def test_the_web_is_named_where_the_walls_are_too_stiff(junctions):
    """The size of the fault, against the 2D section (numerics: 24 elements to a wall and 3 to a ply move it by 2 %)."""
    for far, error in ((True, {"points": 0.20, "faces": 0.13}[junctions]), (False, 0.0)):
        section, laminates = box(far)
        ref = torsion(SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=8, rows_per_ply=2)))
        webs, thin = named(lambda: ThinWalledSectionAnalysis(section, laminates, junctions=junctions))
        assert webs == ({9: 84} if far else {})
        assert torsion(thin) / ref - 1.0 == pytest.approx(error, abs=0.02)


def test_shear_deformable_walls_say_it_with_rigid_corners_only():
    section, laminates = box(True)
    webs, _ = named(lambda: WallMesh.from_thin_walled(section, laminates, elements_along=2))
    assert webs == {9: 84}
    # a joint's own law has the slip
    webs, mesh = named(lambda: WallMesh.from_thin_walled(section, laminates, elements_along=2, corners="straining"))
    assert webs == {}
    ref = torsion(SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=16, rows_per_ply=2)))
    assert torsion(SolidSectionAnalysis(mesh)) == pytest.approx(ref, rel=0.02)


def test_how_finely_the_web_is_drawn_and_which_way_the_skin_does_not_matter():
    section, laminates = box(True)
    whole = webs_on_foam(section, laminates)
    assert webs_on_foam(*box(True, pieces=4)) == pytest.approx({i: whole[9] for i in range(9, 13)})
    # every skin drawn the other way round, its foam still inside
    turned = MidlineGeometry(section.points, [MidlineWall(w.wall_id, *((w.end, w.start) if w.wall_id < 9 else (w.start, w.end)), w.laminate_id)
                                              for w in section.walls])
    other = {i: WallLaminate(lam.lcm_plies[::-1], offset=-lam.offset) if i < 3 else lam for i, lam in laminates.items()}
    assert webs_on_foam(turned, other) == pytest.approx(whole)
    # a core in two plies is one core
    halves = {i: WallLaminate([make_ply(p.material, p.thickness / n, 0.0) for p in lam.lcm_plies for n in [1 + (p.material is FOAM)] for _ in range(n)],
                              offset=lam.offset) for i, lam in laminates.items()}
    assert webs_on_foam(section, halves)[9] == pytest.approx(whole[9], abs=0.02)


@pytest.mark.parametrize("glass, foam, inner, web", [(6e-3, 20e-3, 0.0, WEB), (6e-3, 5e-3, 0.0, WEB), (6e-3, 20e-3, 0.0, [(GLASS, 10e-3)]),
                                                     (6e-3, 20e-3, 1e-3, WEB), (20e-3, 20e-3, 2e-3, WEB)])
def test_the_slip_of_a_foot_against_the_solved_joint(glass, foam, inner, web):
    """The estimate behind the warning, against the slip that the joint's 2D section gives (R2 (R2.24e)), to a quarter: a web that is
    itself a sandwich presses on the foam with its two faces, which the estimate takes as one foot."""
    points = {1: (-0.35, -0.15), 2: (0.0, -0.15), 3: (0.35, -0.15), 4: (0.35, 0.15), 5: (0.0, 0.15), 6: (-0.35, 0.15)}
    ends = [(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 1, 1), (2, 5, 2)]
    section = MidlineGeometry(points, [MidlineWall(i + 1, *e) for i, e in enumerate(ends)])
    laminates = {1: skin(glass, foam, inner), 2: WallLaminate([make_ply(m, t) for m, t in web])}
    law = WallMesh.from_thin_walled(section, laminates, elements_along=2, corners="straining").joint_laws[2]
    assert foot_slip(laminates[1], True, sum(t for _, t in web)) == pytest.approx(law.shear_slips[-1, -1], rel=0.25)


@pytest.mark.parametrize("inner, warned", [(1e-3, True), (2e-3, True), (3e-3, False)])
def test_a_thin_layer_of_glass_under_the_web_is_named_too(inner, warned):
    """Glass of 6 mm in all, ``inner`` of it under the web. Unnamed, the shear stiffness along the web is right to 6 %."""
    section, laminates = box(True)
    laminates = {1: skin(1e-3, 25e-3, inner), 2: skin(6e-3 - inner, 20e-3, inner), 3: laminates[3]}
    webs, thin = named(lambda: ThinWalledSectionAnalysis(section, laminates))
    assert set(webs) == ({9} if warned else set())
    ref = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=8, rows_per_ply=2)).flexibility
    along = lambda f: 1.0 / (f[4, 4] - f[4, 5]**2 / f[5, 5])  # noqa: E731
    over = along(np.linalg.inv(thin.stiffness)) / along(ref) - 1.0
    assert over > 0.1 if warned else abs(over) < 0.06
