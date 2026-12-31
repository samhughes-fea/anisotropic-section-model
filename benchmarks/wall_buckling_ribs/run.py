"""A made-up box with ribs: finite strips with the half-wave capped at the rib spacing, against a shell model (R19 section 3.6).

    python benchmarks/wall_buckling_ribs/run.py       # prints the table of README.md, about 3 minutes
"""

import warnings

import numpy as np
from laminate_constitutive_model import FSDTModel
from shell_fem import DOF, BoundaryConditions, FEAMesh, LoadCase, linear_buckling

from anisotropic_section_model.thin_walled import (
    MidlineGeometry,
    MidlineWall,
    ThinWalledSectionAnalysis,
    WallLaminate,
    card_from_constants,
    make_ply,
)
from anisotropic_section_model.thin_walled.wall_buckling import wall_buckling

GLASS = card_from_constants(40e9, 12e9, 4e9, 0.28, 4e9, 4e9, 1900.0)
FOAM = card_from_constants(60e6, 60e6, 23e6, 0.3, 23e6, 23e6, 60.0)
WIDTH, DEPTH = 0.4, 0.2
CORNERS = {1: (-WIDTH / 2, -DEPTH / 2), 2: (WIDTH / 2, -DEPTH / 2), 3: (WIDTH / 2, DEPTH / 2), 4: (-WIDTH / 2, DEPTH / 2)}
#: axial force [N] and torque [N m]
LOADS = {"compression": (-1e4, 0.0), "torque": (0.0, 1e3), "torque the other way": (0.0, -1e3), "both": (-1e4, 1e3)}
#: face angles from the outside in (0.5 mm glass plies, the other face mirrored), core [m] and rib spacing [m]
CASES = [((45, -45), 0.01, 0.2), ((45, -45), 0.01, 0.4), ((45, -45), 0.01, 0.8), ((45, 45), 0.01, 0.4),
         ((45, -45), 0.0, 0.2), ((45, -45), 0.0, 0.4), ((45, -45), 0.0, 0.8), ((45, 45), 0.0, 0.4)]


def section(angles, core):
    faces = [make_ply(GLASS, 5e-4, a) for a in angles]
    lam = WallLaminate(faces + ([make_ply(FOAM, core, 0)] if core else []) + faces[::-1])
    return ThinWalledSectionAnalysis(MidlineGeometry(CORNERS, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]), {1: lam})


def strips(an, load, bay):
    return wall_buckling(an, [load[0], 0, 0, 0, 0, load[1]], longest=bay).load_factor


def shell(an, load, bay, bays=3, size=0.05, upright=True):
    """Lowest load factor of ``bays`` bays of quadratic shells.

    At each rib, the ends included, the walls have the section model's own displacement in the section plane for the load (so the
    ribs do not disturb the state before buckling) and none beyond it. ``upright`` also stops the wall's cross lines from
    turning along the rib, as a rib bonded to both faces does."""
    N, T = load
    lam = an.laminates[1]
    F = np.array([N, 0, 0, 0, 0, T], dtype=float)
    hoop, twist = an.law_strains_at(1, WIDTH / 2, F)[1], np.linalg.solve(an.stiffness, F)[5]
    ring = []
    for i in range(4):
        a, b = np.array(CORNERS[i + 1]), np.array(CORNERS[(i + 1) % 4 + 1])
        n = 2 * max(1, round(np.linalg.norm(b - a) / size))
        ring += [a + (b - a) * j / n for j in range(n)]
    m, per_bay = len(ring), 2 * max(1, round(bay / size))
    nx, mesh = per_bay * bays, FEAMesh()

    def node(i, j):
        return i * m + j % m + 1

    for i in range(nx + 1):
        for j in range(m):
            if not (i % 2 and j % 2):
                mesh.add_node(node(i, j), (i * bay / per_bay, *ring[j]))
    for i in range(0, nx, 2):
        for j in range(0, m, 2):
            at = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
            mesh.add_element(mesh.n_elements + 1, [node(i + a, j + b) for a, b in at], lam.laminate, FSDTModel("equilibrium"),
                             element_type="quad8", material_axis=(1, 0, 0))
    bcs = BoundaryConditions()
    for i in range(0, nx + 1, per_bay):
        turn = twist * i * bay / per_bay
        for j, (y, z) in enumerate(ring):
            bcs.fix([node(i, j)], [DOF.UY], float(hoop * y - turn * z)).fix([node(i, j)], [DOF.UZ], float(hoop * z + turn * y))
        if upright:
            bcs.fix([node(i, j) for j in range(m)], [DOF.RX])
    bcs.fix([node(2 * (nx // 4), 0)], [DOF.UX])
    ends = LoadCase()
    for i, sign in ((0, -1), (nx, 1)):
        for j in range(0, m, 2):
            ends.add_line_load([node(i, j), node(i, j + 1), node(i, j + 2)], (sign * N / (2 * (WIDTH + DEPTH)), 0, 0))
    return float(linear_buckling(mesh, bcs, ends, n_modes=1).load_factors[0])


def main():
    warnings.simplefilter("ignore")
    print("| Faces | Core | Rib spacing | " + " | ".join(LOADS) + " |\n|---|---|---|" + "---|" * len(LOADS))
    for angles, core, bay in CASES:
        an = section(angles, core)
        off = [100 * (strips(an, load, bay) / shell(an, load, bay) - 1) for load in LOADS.values()]
        print(f"| {list(angles)} | {1e3 * core:.0f} mm | {bay} m | " + " | ".join(f"{x:+.1f} %" for x in off) + " |", flush=True)


if __name__ == "__main__":
    main()
