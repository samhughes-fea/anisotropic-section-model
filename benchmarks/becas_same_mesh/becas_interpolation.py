"""Where BECAS puts a point inside a curved 8-node element, and what that does to its results.

BECAS 3.3 locates the points at which it integrates the mass and reads the strains with shape
functions of its own. On the third edge (corners 3 and 4) the mid-side node's departure from the
straight edge gets half its weight, so a point of a ``Q8`` whose third edge is curved is placed

    -1/2 N7 (x7 - (x3 + x4) / 2)

away from where the element's map (and ASM) puts it. On straight edges with centred mid-side nodes
the departure is zero, and so is the difference. The 6 x 6 is not affected.

This was found from the numbers, not from anything printed by BECAS: ASM's own integration with its
points moved by this offset gives BECAS's mass matrix to round-off, and ASM's strains with
the beam's curvatures and twist taken at the moved point give BECAS's element-centre stresses. The
functions here do both, so that the benchmark can tell this difference from any other.
"""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np

from anisotropic_section_model.solid.elements import quadrature, shape


def position_offset(kind: str, xi: float, eta: float, X: np.ndarray) -> np.ndarray:
    """BECAS's position of ``(xi, eta)`` minus the element's, for corner and mid-side nodes ``X``."""
    if kind != "Q8":
        return np.zeros(2)
    return -0.5 * shape(kind, xi, eta)[0][6] * (X[6] - 0.5 * (X[2] + X[3]))


def mass_properties(mesh) -> Dict[str, float]:
    """``SolidSectionAnalysis.mass_properties`` with the points where BECAS puts them."""
    t = np.zeros(6)
    for conn, kind, material in zip(mesh.elements, mesh.kinds, mesh.material_ids):
        X = mesh.nodes[conn]
        for (xi, eta), w in zip(*quadrature(kind)):
            N, dN = shape(kind, xi, eta)
            y, z = N @ X + position_offset(kind, xi, eta, X)
            dm = w * np.linalg.det(dN @ X) * mesh.materials[material].rho
            t += dm * np.array([1.0, y, z, z * z, y * y, y * z])
    m, my, mz, yy, zz, yz = (float(v) for v in t)
    return dict(m=m, y_m=my / m, z_m=mz / m, I_yy=yy, I_zz=zz, I_yz=yz, I_p=yy + zz)


def stress_offset(mesh, element: int, xi: float, eta: float, strains: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """What the offset adds to the stress at ``(xi, eta)``, in section and in material axes (ASM's
    Voigt orders), for beam ``strains`` ``[eps, kappa_y, kappa_z, gamma_y, gamma_z, kappa_x]``."""
    dy, dz = position_offset(mesh.kinds[element], xi, eta, mesh.nodes[mesh.elements[element]])
    _, ky, kz, _, _, kx = strains
    s = mesh.element_stiffness(element) @ np.array([dz * ky - dy * kz, 0.0, 0.0, 0.0, dy * kx, -dz * kx])
    R = mesh.element_axes(element)
    S = R.T @ np.array([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]]) @ R
    return s, np.array([S[0, 0], S[1, 1], S[2, 2], S[1, 2], S[0, 2], S[0, 1]])
