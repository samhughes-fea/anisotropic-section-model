"""Tubes that change shape along the span: GBT sections on a small beam against shell-fem.

    python benchmarks/gbt_changing_tube/run.py            # the beams, against the stored shells
    python benchmarks/gbt_changing_tube/run.py --shell    # rerun the shells too (needs shell-fem)

Each tube is clamped at the root and carries a rigid plate at the tip, loaded there by a flapwise
force, an edgewise force and a torque. The beam reads its sections through the section contract
(``SectionAnalysis.from_thin_walled``, ``align_gbt_pair``), as 1d-fem does; ``solve_cantilever`` is only
what this check needs. The project's beam elements are 1d-fem's.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from anisotropic_section_model.gbt_alignment import align_gbt_pair
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)

HERE = Path(__file__).resolve().parent
REFERENCE, RESULTS = HERE / "shell_reference.json", HERE / "results.json"
LENGTH, WALL, E, NU, FORCE = 12.0, 0.03, 20e9, 0.3, 1e5
#: tip load -> the tip displacement it is measured by: index into [u_X, u_Y, u_Z, th_X, th_Y, th_Z]
LOADS = {"flap": 0, "edge": 1, "torque": 5}


def _half_axes(case: str, z: float):
    """Half axes along Y and X, and the size of a camber-like ``cos 2 phi`` shift along Y."""
    if case == "linear":            # circle to ellipse, evenly over the whole span
        s = z / LENGTH
        return 1.0 + 0.5 * s, 1.0 - 0.6 * s, 0.0
    if case == "transition":        # the same change over the first half, then a prism
        s = 0.5 - 0.5 * np.cos(np.pi * min(z / 6.0, 1.0))
        return 1.0 + 0.5 * s, 1.0 - 0.6 * s, 0.0
    if case == "steep":             # over the first third, to a lopsided section that then tapers to half its size
        s = 0.5 - 0.5 * np.cos(np.pi * min(z / 4.0, 1.0))
        k = 1.0 - 0.5 * max(0.0, z - 4.0) / 8.0
        return k * (1.0 + 0.5 * s), k * (1.0 - 0.6 * s), 0.2 * k * s
    raise ValueError(case)


CASES = ("linear", "transition", "steep")


def contour(case: str, phi: float, z: float):
    """Mid-surface point (Y, X) of parameter ``phi`` at span ``z``."""
    a, b, c = _half_axes(case, z)
    return a * np.cos(phi) + c * np.cos(2.0 * phi), b * np.sin(phi)


def section(case: str, z: float, n_walls: int) -> ThinWalledSectionAnalysis:
    """The tube's section at ``z`` with ``n_walls`` straight walls."""
    points = {i + 1: contour(case, 2.0 * np.pi * i / n_walls, z) for i in range(n_walls)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n_walls + 1, 1) for i in range(n_walls)]
    return ThinWalledSectionAnalysis(MidlineGeometry(points, walls), {1: WallLaminate.isotropic(E, NU, WALL)},
                                     hoop="restrained")


def beam_sections(case: str, n_elements: int, n_walls: int, modes: int, tapered: bool = True):
    """One aligned section per element, from cuts at its middle, its ends and its neighbours' middles."""
    half = 0.5 * LENGTH / n_elements
    cuts = [section(case, k * half, n_walls) for k in range(2 * n_elements + 1)]
    out = []
    for e in range(n_elements):
        k = 2 * e + 1
        near = dict(gbt_neighbours=[cuts[min(max(k + o, 0), 2 * n_elements)] for o in (-2, -1, 1, 2)],
                    gbt_step=half) if tapered and modes else {}
        s = SectionAnalysis.from_thin_walled(cuts[k], gbt=True, gbt_modes=modes, **near)
        out.append(s if not out else align_gbt_pair(out[-1], s)[0])
    return out


def _strain_rows(L: float, xi: float, p: int, m: int) -> np.ndarray:
    """GBT strains in B per ``[u, theta, b, a, a']`` of the two nodes, the shear strains and ``b`` at mid-element."""
    nd = 6 + p + 2 * m
    t = 0.5 * (1.0 + xi)
    B = np.zeros((6 + 2 * p + 3 * m, 2 * nd))
    for sign, c in ((-1.0 / L, 0), (1.0 / L, nd)):
        B[0, c], B[0, c + 4] = sign, -0.5           # gamma_X = u_X' - theta_Y
        B[1, c + 1], B[1, c + 3] = sign, 0.5        # gamma_Y = u_Y' + theta_X
        for row, dof in ((2, 2), (3, 3), (4, 4), (5, 5)):
            B[row, c + dof] = sign
        for j in range(p):
            B[6 + j, c + 6 + j] = sign
            B[6 + p + j, c + 6 + j] = 0.5
    H = [[1 - 3 * t**2 + 2 * t**3, L * (t - 2 * t**2 + t**3), 3 * t**2 - 2 * t**3, L * (t**3 - t**2)],
         [(-6 * t + 6 * t**2) / L, 1 - 4 * t + 3 * t**2, (6 * t - 6 * t**2) / L, 3 * t**2 - 2 * t],
         [(-6 + 12 * t) / L**2, (-4 + 6 * t) / L, (6 - 12 * t) / L**2, (6 * t - 2) / L]]
    for k in range(m):
        c = 6 + p + 2 * k
        for order, start in ((2, 6 + 2 * p), (1, 6 + 2 * p + m), (0, 6 + 2 * p + 2 * m)):
            B[start + k, [c, c + 1, nd + c, nd + c + 1]] = H[order]
    return B


def solve_cantilever(sections, modes: int):
    """Tip displacement under each load: root clamped, tip section plane and undistorted."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    ne, L = len(sections), LENGTH / len(sections)
    p = sections[0].gbt_sv_modes
    nd = 6 + p + 2 * modes
    rows, cols, vals = [], [], []
    for e, s in enumerate(sections):
        D = s.gbt_stiffness
        Ke = sum(0.5 * L * w * (B := _strain_rows(L, x, p, modes)).T @ D @ B
                 for x, w in zip(*np.polynomial.legendre.leggauss(4)))
        dofs = np.arange(e * nd, (e + 2) * nd)
        rows.append(np.repeat(dofs, 2 * nd))
        cols.append(np.tile(dofs, 2 * nd))
        vals.append(np.asarray(Ke).ravel())
    n = (ne + 1) * nd
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    free = np.arange(nd, ne * nd + 6)
    A = K[free][:, free]
    scale = sp.diags(1.0 / np.sqrt(A.diagonal()))
    lu = spla.splu((scale @ A @ scale).tocsc())
    out = {}
    for name, dof in LOADS.items():
        f = np.zeros(n)
        f[ne * nd + dof] = FORCE
        u = scale @ lu.solve(scale @ f[free])
        out[name] = float(u[len(free) - 6 + dof])
    return out


def shell(case: str, n_around: int = 24, n_along: int = 36):
    """The same tip displacements from shell-fem's curved 8-node shell."""
    from laminate_constitutive_model import FSDTModel
    from shell_fem import DOF, BoundaryConditions, LoadCase, StructuralGlobalSolver, add_reference_node, rigid_link
    # shell_fem.structured_mesh from the first pinned shell-fem that has it (its issue 224)
    from shell_fem.pre_processing.mesh_library.builders import _structured
    from shell_fem.verification.shell_benchmarks import isotropic_laminate

    def point(s, t):
        y, x = contour(case, 2.0 * np.pi * s, t * LENGTH)
        return np.array([x, y, t * LENGTH])

    named = _structured(n_around, n_along, point, isotropic_laminate(E, NU, WALL), FSDTModel(), "quad8_curved",
                        ("", "", "root", "tip"), {}, periodic_u=True)
    bcs = BoundaryConditions()
    bcs.clamp(named.nodes("root"))
    tip = add_reference_node(named.mesh, (0.0, 0.0, LENGTH))
    rigid_link(named.mesh, bcs, tip, named.nodes("tip"))
    dofs = [DOF.UX, DOF.UY, DOF.UZ, DOF.RX, DOF.RY, DOF.RZ]
    return {name: float(StructuralGlobalSolver().solve(named.mesh, bcs, LoadCase().add_nodal_load(tip, dofs[d], FORCE))
                        .node_displacement(tip)[d]) for name, d in LOADS.items()}


def beam_over_shell(case: str, n_elements: int, n_walls: int, modes: int, tapered: bool = True):
    """Beam's tip displacements divided by the stored shell's."""
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))["cases"][case]
    u = solve_cantilever(beam_sections(case, n_elements, n_walls, modes, tapered), modes)
    return {name: u[name] / ref[name] for name in LOADS}


def main() -> None:
    """Run the beams (and with ``--shell`` the shells) and write the results."""
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--shell", action="store_true", help="rerun the shell reference (needs shell-fem)")
    if parser.parse_args().shell:
        import importlib.metadata as md

        ref = {"code": f"shell-fem {md.version('shell-fem')}", "element": "quad8_curved", "mesh": [24, 36],
               "cases": {c: shell(c) for c in CASES}}
        REFERENCE.write_text(json.dumps(ref, indent=1) + "\n", encoding="utf-8")
    out = {"elements": 48, "walls": 32, "cases": {}}
    models = {"rigid section": (0, False), "modes, prismatic sections": (6, False), "modes, changing sections": (6, True)}
    for case in CASES:
        out["cases"][case] = {name: beam_over_shell(case, 48, 32, m, t) for name, (m, t) in models.items()}
        for name, r in out["cases"][case].items():
            print(f"{case:<11} {name:<26}" + "".join(f"  {k} {v:.3f}" for k, v in r.items()), flush=True)
    RESULTS.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
