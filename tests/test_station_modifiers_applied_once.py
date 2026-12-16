"""``with_pretwist`` and ``with_taper`` are applied once to a section (SA-002, contract 3.12).

Each adds its coupling to the stiffnesses of the section it is called on. A second call on
the result added the coupling again: twice the taper's 6 x 6, and for the pretwist the
coupling of the sum of the rates plus a spurious ``2 k1 k2 int E r^4`` in the twist
stiffness. Like ``with_curvature`` (``curvature``), the section now records what was
applied (``pretwist``, ``tapered``), and a second call is refused.
"""

import numpy as np
import pytest

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis


class _Taper:
    """A taper coupling with a known 6 x 6 (``SectionTaper``'s interface)."""

    def matrix(self):
        m = np.zeros((6, 6))
        m[0, 2] = m[2, 0] = 1.0e5
        return m


@pytest.fixture(scope="module")
def straight():
    mesh = SectionMesh.rectangle(0.1, 0.03, 12, 4, SolidMaterial.isotropic(70e9, 0.3, 2700.0))
    return SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))


def test_contract_minor_is_3_12():
    assert SECTION_API_VERSION >= (3, 12)


def test_the_section_records_its_pretwist(straight):
    assert straight.pretwist is None
    twisted = straight.with_pretwist(0.2)
    assert twisted.pretwist == 0.2
    assert twisted.with_pretwist(0.0) is twisted
    # carried through the frame conversion and the other modifiers
    assert twisted.with_curvature(0.5, 0.0).pretwist == 0.2


def test_pretwisting_twice_is_refused(straight):
    twisted = straight.with_pretwist(0.2)
    with pytest.raises(ValueError, match="already applied"):
        twisted.with_pretwist(0.1)
    # the total rate applied once is the coupling of the sum (what a second call should have been)
    once = straight.with_pretwist(0.3)
    assert not np.allclose(once.stiffness, twisted.stiffness)


def test_tapering_twice_is_refused(straight):
    tapered = straight.with_taper(_Taper())
    assert tapered.tapered and not straight.tapered
    np.testing.assert_allclose(tapered.stiffness - straight.stiffness, _Taper().matrix(), atol=1e-6)
    with pytest.raises(ValueError, match="already applied"):
        tapered.with_taper(_Taper())


def test_the_modifiers_still_compose_once_each(straight):
    both = straight.with_pretwist(0.2).with_taper(_Taper()).with_curvature(0.5, 0.0)
    assert both.pretwist == 0.2 and both.tapered and both.curvature == (0.5, 0.0)
