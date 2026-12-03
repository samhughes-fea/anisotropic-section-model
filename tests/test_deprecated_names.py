"""Names deprecated on the way to 1.0: they still resolve, with a ``DeprecationWarning``."""

import pytest

from anisotropic_section_model import ThinWalledSection as TopThinWalledSection
from anisotropic_section_model import Wall as TopWall
from anisotropic_section_model import thin_walled
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, thin_walled_geometry


@pytest.mark.parametrize("module", [thin_walled, thin_walled_geometry])
@pytest.mark.parametrize("old, new", [("ThinWalledSection", MidlineGeometry), ("Wall", MidlineWall)])
def test_old_engine_geometry_names_warn_and_resolve(module, old, new):
    with pytest.warns(DeprecationWarning, match=new.__name__):
        assert getattr(module, old) is new


def test_old_names_import_with_a_warning():
    with pytest.warns(DeprecationWarning, match="MidlineGeometry"):
        from anisotropic_section_model.thin_walled import ThinWalledSection  # noqa: F401
    with pytest.warns(DeprecationWarning, match="MidlineWall"):
        from anisotropic_section_model.thin_walled.thin_walled_geometry import Wall  # noqa: F401


def test_the_top_level_names_are_the_laminate_section_and_its_wall():
    assert TopThinWalledSection is not MidlineGeometry
    assert TopWall is not MidlineWall
    assert "ThinWalledSection" not in thin_walled.__all__ and "Wall" not in thin_walled.__all__


def test_unknown_names_still_raise():
    with pytest.raises(AttributeError):
        thin_walled.NoSuchName  # noqa: B018
    with pytest.raises(AttributeError):
        thin_walled_geometry.NoSuchName  # noqa: B018


def test_from_isotropic_takes_i_p_only():
    from anisotropic_section_model.section_analysis import SectionAnalysis

    kw = dict(E=70e9, G=26e9, A=0.01, I_y=2e-5, I_z=5e-6, J_t=1e-5)
    with pytest.raises(TypeError):
        SectionAnalysis.from_isotropic(**kw, I_x=3e-5)


def test_the_laminate_section_keeps_its_engine_geometry():
    import numpy as np
    from laminate_constitutive_model import Laminate, create_default_library

    from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis

    lam = Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 0.004)
    pts = np.array([[0.0, 0.0], [0.2, 0.0], [0.2, 0.1], [0.0, 0.1]])
    s = TopThinWalledSection(pts, [(0, 1, lam), (1, 2, lam), (2, 3, lam), (3, 0, lam)])
    assert isinstance(s.geometry, MidlineGeometry)
    assert isinstance(s.analysis, ThinWalledSectionAnalysis)
    assert s.geometry.n_cells == s.n_cells == 1
