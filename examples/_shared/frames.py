"""The two frames the examples meet, and the conversions at their boundary.

Every section result of ``anisotropic_section_model`` is in the geometry kernel's blade
frame B (``axes``): ``X`` flapwise towards the suction side, ``Y`` edgewise towards the
trailing edge, ``Z`` root to tip, right-handed. Shell meshes (the kernel's, shell-fem's
and the boxes built here) and solid ``SectionMesh`` coordinates are in the kernel's
Cartesian order ``(x, y, z) = (Y, X, Z)``, a reflection of B: points and forces swap
their first two components, and moments and rotations about the beam axis also change
sign (kernel R1.27 to R1.29).

These helpers convert where an example passes a section result to a shell model, or a
shell result to a section: section points to mesh points, B loads to mesh loads, and
mesh displacements to B. Section drawings put ``Y`` across and ``X`` up (``yx``), the
usual view of a blade section with the trailing edge to the right and the suction side
up, looking from the root towards the tip.
"""

from __future__ import annotations

import numpy as np

from anisotropic_section_model import axes

#: mesh degree of freedom (x, y, z, rx, ry, rz) for each B degree of freedom, and its sign
_MESH_DOF = (1, 0, 2, 4, 3, 5)
_MESH_SIGN = (1.0, 1.0, 1.0, -1.0, -1.0, -1.0)


def mesh_xy(point_b):
    """A section point (X, Y), or an (..., 2) array of them, as mesh (x, y)."""
    return axes.point_to_swapped(point_b)


def section_xy(point_mesh):
    """Mesh (x, y) points, (..., 2), or the first two columns of (..., 3) points, as (X, Y)."""
    p = np.asarray(point_mesh, dtype=float)
    return axes.point_from_swapped(p[..., :2])


def add_load(case, node, dof, value):
    """``case.add_nodal_load`` for a load on B degree of freedom ``dof`` (F_X, F_Y, F_Z,
    M_X, M_Y, M_Z = 0 to 5)."""
    case.add_nodal_load(node, _MESH_DOF[dof], _MESH_SIGN[dof] * float(value))
    return case


def mesh_force(force_b):
    """A force (F_X, F_Y, F_Z) as a mesh force (f_x, f_y, f_z)."""
    f = np.asarray(force_b, dtype=float)
    return (float(f[1]), float(f[0]), float(f[2]))


def section_displacement(d_mesh):
    """Mesh nodal displacements (..., >= 3: u_x, u_y, u_z[, rotations]) as (u_X, u_Y, u_Z)."""
    d = np.asarray(d_mesh, dtype=float)
    return d[..., [1, 0, 2]]


def mesh_twist(twist_mesh):
    """A rotation about the mesh's z as a twist about B's Z (the same axis, opposite sign)."""
    return -np.asarray(twist_mesh, dtype=float)


def yx(points):
    """(Y, X) columns of section points, to draw with ``Y`` across and ``X`` up."""
    p = np.asarray(points, dtype=float)
    return p[..., 1], p[..., 0]
