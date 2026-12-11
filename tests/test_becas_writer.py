"""``external.becas.write_becas`` refuses a mesh it cannot write faithfully (SM-006, #189)."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.external.becas import read_becas, write_becas
from anisotropic_section_model.solid import SectionMesh, SolidMaterial

MAT = SolidMaterial(140e9, 10e9, 10e9, 5e9, 5e9, 3.5e9, 0.3, 0.3, 0.4, 1500.0)


def _two_squares(ties=None):
    """Two unit Q4 squares side by side; with ``ties`` the second one's left nodes are its
    own, tied onto the first one's right edge."""
    nodes = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [2, 0], [2, 1], [1, 0], [1, 1]], float)
    right = [6, 4, 5, 7] if ties else [1, 4, 5, 2]
    elements = [np.array([0, 1, 2, 3]), np.array(right)]
    return SectionMesh(nodes, elements, ["Q4", "Q4"], [1, 1], [0.0, 0.0], [0.0, 0.0], {1: MAT},
                       ties=ties or {})


def test_writes_an_untied_mesh(tmp_path):
    mesh = _two_squares()
    back = read_becas(write_becas(mesh, tmp_path / "m"))
    assert np.allclose(back.nodes, mesh.nodes)
    assert len(back.elements) == 2


def test_refuses_a_tied_mesh_and_names_the_nodes(tmp_path):
    mesh = _two_squares(ties={6: [(1, 1.0)], 7: [(2, 1.0)]})
    with pytest.raises(ValueError, match=r"ties 2 node\(s\).*6, 7"):
        write_becas(mesh, tmp_path / "m")
    assert not (tmp_path / "m" / "E2D.in").exists()
