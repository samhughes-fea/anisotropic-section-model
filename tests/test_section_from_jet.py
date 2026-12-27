"""ThinWalledSection.from_section_jet: the section of the kernel's blade field (kernel
decision 0041, plan CR7s). At a station the jet is the kernel's builder cut, so its
stiffness equals from_geometry's exactly; between stations it moves by at most the
field's gap bound."""

import pytest

from anisotropic_section_model import ThinWalledSection
from laminate_constitutive_model import Laminate, create_default_library
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from laminate_binding import by_kind  # noqa: E402

blade = pytest.importorskip("implicit_geometry_kernel.blade")
# the pinned kernel (requirements/geometry.txt) has the probe: a kernel without it fails here
# rather than skipping, so a broken pin cannot hide these tests
assert hasattr(blade, "probe"), "the installed kernel has no section probe (kernel plan CR7s)"

STIFFNESS = ("EA", "EI_XX", "EI_YY", "GJ")


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.2, Airfoil.naca4("0024"), twist=8.0, pitch_axis=0.3),
                Station(4.0, 0.7, Airfoil.naca4("2412"), twist=0.0, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.002,
                         pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def field(geo):
    return blade.BladeField(geo)


@pytest.fixture(scope="module")
def laminates():
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return by_kind({
        "skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
        "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
        "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3),
    })


@pytest.mark.parametrize("s", [0.0, 4.0])
def test_at_a_station_the_jet_gives_the_cut_s_stiffness(geo, field, laminates, s):
    jet = blade.probe(field, s)
    from_jet = ThinWalledSection.from_section_jet(jet, laminates)
    from_cut = ThinWalledSection.from_geometry(geo.section_at(s), laminates)
    for name in STIFFNESS:
        assert getattr(from_jet, name) == getattr(from_cut, name), name
    assert from_jet.provenance.gap_bound_m == 0.0 and from_jet.z == s


def test_between_stations_the_jet_stays_near_the_cut(geo, field, laminates):
    jet = blade.probe(field, 1.37)
    from_jet = ThinWalledSection.from_section_jet(jet, laminates)
    from_cut = ThinWalledSection.from_geometry(geo.section_at(jet.z), laminates)
    assert 0.0 < from_jet.provenance.gap_bound_m <= from_jet.provenance.fidelity
    for name in STIFFNESS:
        assert getattr(from_jet, name) == pytest.approx(getattr(from_cut, name), rel=5e-3), name


def test_an_unknown_jet_version_is_refused(field, laminates):
    jet = blade.probe(field, 0.0)

    class Later:
        version = (1, 0)

        def __getattr__(self, name):
            return getattr(jet, name)

    with pytest.raises(ValueError, match="version"):
        ThinWalledSection.from_section_jet(Later(), laminates)


def test_a_jet_on_the_normal_plane_is_refused(field, laminates):
    """A normal-plane jet's points are in its plane's basis, not frame B (wrong on prebent or
    swept blades), so it is refused rather than read as B."""
    jet = blade.probe(field, 1.37, plane="normal")
    with pytest.raises(ValueError, match="normal"):
        ThinWalledSection.from_section_jet(jet, laminates)
