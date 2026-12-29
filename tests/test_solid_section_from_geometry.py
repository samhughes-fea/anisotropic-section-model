"""2D section meshes of implicit-geometry-kernel cuts, against the thin-walled section of the same cut.

On thin isotropic walls the 2D and thin-walled (``hoop="free"``) models agree to the
order of ``t / b`` at the corners. The composite 2D-F section also differs by the cap
material the mesher puts under the webs: a cap that ends under a web is carried to the
web's far face, so the web lands on one face (about +0.6 % in EA here).
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402

from laminate_constitutive_model import Ply
from anisotropic_section_model.solid.from_geometry import (  # noqa: E402
    section_mesh_from_cut,
    write_section_mesh_2d,
)
from anisotropic_section_model.solid.from_kernel import kernel_layer_split  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh, parse_section_mesh_2d  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut  # noqa: E402
from laminate_binding import by_kind  # noqa: E402

GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
ISO = card_from_constants(E1=70e9, E2=70e9, G12=26.9e9, nu12=0.3, G13=26.9e9, G23=26.9e9, rho=2700.0)


def lam(mat, angles, t=0.5e-3):
    return WallLaminate([Ply(mat, t, a) for a in angles])


COMPOSITE = by_kind({"skin": lam(GLASS, [0, 45, -45, -45, 45, 0]), "web": lam(GLASS, [45, -45, -45, 45]),
                     "cap": lam(CARBON, [0] * 16)})
ISOTROPIC = by_kind({"skin": lam(ISO, [0] * 6), "web": lam(ISO, [0] * 4), "cap": lam(ISO, [0] * 16)})


def stations():
    af = Airfoil.naca4("0024")
    return [Station(0.0, 1.0, af, pitch_axis=0.3), Station(6.0, 1.0, af, pitch_axis=0.3)]


def numbers(a):
    K = a.classical_stiffness
    yt, zt = a.tension_centre
    EA = K[0, 0]
    return {"EA": EA, "EI_flap": K[1, 1] - EA * zt**2, "EI_edge": K[2, 2] - EA * yt**2,
            "GJ": 1.0 / a.flexibility[5, 5], "shear_centre_y": a.shear_centre[0]}


def compare(cut, lams, h):
    mesh = section_mesh_from_cut(cut, lams, element_size=h)
    return mesh, numbers(SolidSectionAnalysis(mesh)), numbers(thin_walled_from_cut(cut, lams).analysis())


def pinched(layout):
    return BladeGeometry(stations(), layout, 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)


@lru_cache(maxsize=None)
def on_the_kernels_mesh(layout):
    """The isotropic section on the geometry kernel's own mesh, whose skins are one piece where they touch."""
    cut = pinched(layout)
    mesh = section_solid_mesh(cut, element_size=0.01, order=2, regions="walls", split=kernel_layer_split(cut, ISOTROPIC))
    return numbers(SolidSectionAnalysis(SectionMesh.from_kernel(mesh, ISOTROPIC, origin=cut.offset)))


@pytest.mark.parametrize("layout", ["0A-LC-0R", "2A-F-LC-0R"])
def test_isotropic_layouts_match_thin_walled(layout):
    mesh, a, b = compare(pinched(layout), ISOTROPIC, 0.01)
    for key in ("EA", "EI_flap", "EI_edge", "GJ"):
        assert a[key] == pytest.approx(b[key], rel=5e-3), key
    # the shear centre against the kernel's mesh: this one leaves the skins apart ahead of the tip (D6 SM-038).
    # 0.1 % of the chord; measured 0.3 mm on both
    assert on_the_kernels_mesh(layout)["shear_centre_y"] == pytest.approx(b["shear_centre_y"], abs=1e-3)
    # the mesh conforms: every interior edge is shared, so there are no ties
    assert not mesh.ties


@pytest.mark.xfail(strict=True, reason="D6 SM-038: section_mesh_from_cut leaves the skins apart where they touch")
def test_the_shear_centre_of_both_solid_meshes():
    """Numerics: two meshes of one section, within 0.1 % of the chord as above. Measured 2.1 mm apart, and more on a finer mesh."""
    mesh = section_mesh_from_cut(pinched("0A-LC-0R"), ISOTROPIC, element_size=0.01)
    assert numbers(SolidSectionAnalysis(mesh))["shear_centre_y"] == pytest.approx(
        on_the_kernels_mesh("0A-LC-0R")["shear_centre_y"], abs=1e-3)


def test_composite_box_spar_section():
    cut = BladeGeometry(stations(), "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)
    mesh, a, b = compare(cut, COMPOSITE, 0.02)
    for key in ("EA", "EI_flap", "EI_edge", "GJ"):
        assert a[key] == pytest.approx(b[key], rel=0.02), key
    # the solid shear centre moves from 5.9 mm at this element size to 5.2 mm at 2 mm; the
    # thin-walled one (caps carried as an eccentricity on the skin mid-surface) is 5.0 mm
    assert a["shear_centre_y"] == pytest.approx(b["shear_centre_y"], abs=1.5e-3)
    assert {"shear_web_0", "shear_web_1", "spar_cap_suction_surface"} <= set(mesh.labels)
    # one row of elements per ply: the cap carries 16 rows, the skin 6, the webs 4
    n_cap = sum(1 for lb in mesh.labels if lb == "spar_cap_suction_surface")
    assert n_cap % 16 == 0


def test_mesh_refinement_converges():
    cut = BladeGeometry(stations(), "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)
    coarse = numbers(SolidSectionAnalysis(section_mesh_from_cut(cut, COMPOSITE, element_size=0.02)))
    fine = numbers(SolidSectionAnalysis(section_mesh_from_cut(cut, COMPOSITE, element_size=0.01)))
    for key in ("EA", "EI_flap", "GJ"):
        assert coarse[key] == pytest.approx(fine[key], rel=2e-3), key


def test_write_and_read_section_mesh_2d(tmp_path):
    cut = BladeGeometry(stations(), "0A-LC-0R", 0.003, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)
    mesh = section_mesh_from_cut(cut, ISOTROPIC, element_size=0.03, section_id=7)
    path = tmp_path / "section_mesh_2d.txt"
    write_section_mesh_2d(str(path), {7: mesh})
    back = parse_section_mesh_2d(str(path), {})[7]
    assert len(back.elements) == len(mesh.elements)
    np.testing.assert_allclose(back.nodes, mesh.nodes)
    assert back.properties()["A"] == pytest.approx(mesh.properties()["A"], rel=1e-12)
    assert back.stations == mesh.stations


def test_cut_mesh_stations_are_columns_across_the_wall():
    cut = BladeGeometry(stations(), "0A-LC-0R", 0.003, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)
    mesh = section_mesh_from_cut(cut, COMPOSITE, element_size=0.02)
    assert mesh.stations is not None and None not in mesh.stations
    for st in set(mesh.stations):
        els = [e for e, s in enumerate(mesh.stations) if s == st]
        assert len({round(mesh.alpha[e], 9) for e in els}) == 1           # one wall direction
        assert len({tuple(sorted(mesh.elements[e][:2])) for e in els}) == len(els)


def test_missing_laminate_names_the_wall():
    cut = BladeGeometry(stations(), "1A-F-LC-0R", 0.003, 0.008, 0.002, pitch_axis=0.3, trailing_edge="pinch").section_at(1.0)
    with pytest.raises(KeyError, match="shear_web_0"):
        section_mesh_from_cut(cut, by_kind({"skin": ISOTROPIC["skin"]}))


THICK = by_kind({"skin": lam(GLASS, [0, 45, -45, -45, 45, 0], t=3e-3), "web": lam(GLASS, [45, -45, -45, 45], t=2e-3),
                 "cap": lam(CARBON, [0] * 8, t=3e-3)})


def _overlapping_elements(mesh):
    """Pairs of elements where one's centroid lies inside the other's corner quadrilateral."""
    X = np.asarray(mesh.nodes, float)
    quads = [X[c[:4]] for c in mesh.elements]
    cents = np.array([q.mean(axis=0) for q in quads])
    n = 0
    for i, q in enumerate(quads):
        e = np.roll(q, -1, axis=0) - q
        d = cents[:, None, :] - q[None, :, :]
        cross = e[None, :, 0] * d[:, :, 1] - e[None, :, 1] * d[:, :, 0]
        inside = np.all(cross > 0, axis=1) | np.all(cross < 0, axis=1)
        inside[i] = False
        n += int(inside.sum())
    return n


def test_thick_skins_closing_at_a_sharp_trailing_edge():
    """18 mm skins on a 1 m NACA 0024 close on each other over the last few per cent of chord.

    Each side fills only up to the medial axis there, so no element is inverted and the two
    sides do not overlap (before, an element at the tip inverted and the skins overlapped).
    """
    cut = BladeGeometry(stations(), "2D-F-LC-0R", 0.018, 0.024, 0.008, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)
    mesh = section_mesh_from_cut(cut, THICK, element_size=0.01)
    assert _overlapping_elements(mesh) == 0
    a = numbers(SolidSectionAnalysis(mesh))
    b = numbers(thin_walled_from_cut(cut, THICK).analysis())
    # the 2D caps reach the webs' outer faces, so a few per cent more axial and flap stiffness
    for key, tol in (("EA", 0.04), ("EI_flap", 0.04), ("EI_edge", 0.015), ("GJ", 0.02)):
        assert a[key] == pytest.approx(b[key], rel=tol), key
