"""A made-up 60 m blade given as tables, written as a windIO file and as a BeamDyn deck.

The blade is nobody's design. Each station is six fibres (two spar caps, the two skins'
middles, the leading and the trailing edge) with smooth, invented stiffnesses and masses.
Summing the fibres fills all 36 entries of the 6 x 6 stiffness and a mass matrix with an
offset, turned mass centre.

Nothing here uses ``anisotropic_section_model``, so the two files check its readers and
writers from outside: the windIO file holds the scalar fields (K11..K66, mass, cm_x,
cm_y, i_edge, i_flap, i_plr, i_cp), each from its own sum over the fibres, on other grids than the
reference axis and the twist; the deck, in OpenFAST 4's format with its own layout, holds the
full matrices, from the strain and the velocity of each fibre.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

LENGTH = 60.0
NAME = "Made-up 60 m blade"
ETA = np.array([0.0, 0.03, 0.08, 0.15, 0.24, 0.34, 0.45, 0.56, 0.67, 0.77, 0.86, 0.94, 1.0])
KEY_POINTS = 21


def fibres(eta: float):
    """Position (n, 2), stiffness (n, 3, 3) on [gamma_x, gamma_y, eps] and mass (n,) of a station's fibres."""
    chord, depth = 3.2 - 2.4 * eta, 0.9 - 0.75 * eta
    x = depth * np.array([0.5, -0.5, 0.42, -0.38, 0.05, 0.02])                   # X: flapwise
    y = chord * np.array([0.02, 0.05, 0.25, 0.28, -0.29, 0.68])                  # Y: towards the trailing edge
    taper = (1.0 - 0.9 * eta) ** 1.5
    ea = 1e9 * taper * np.array([2.0, 1.8, 0.35, 0.33, 0.30, 0.45])
    gx, gy = ea * np.array([0.04, 0.04, 0.05, 0.05, 0.30, 0.20]), ea * np.array([0.25, 0.25, 0.30, 0.30, 0.05, 0.10])
    D = np.zeros((6, 3, 3))
    D[:, 0, 0], D[:, 1, 1], D[:, 2, 2] = gx, gy, ea
    D[:, 1, 2] = D[:, 2, 1] = ea * np.array([0.08, 0.07, 0.0, 0.0, 0.0, 0.02])   # off-axis plies
    D[:, 0, 2] = D[:, 2, 0] = ea * np.array([0.0, 0.0, 0.01, 0.01, 0.03, 0.02])
    return np.column_stack([x, y]), D, taper * np.array([110.0, 100.0, 45.0, 42.0, 40.0, 38.0])


def matrices():
    """Stiffness and mass (n, 6, 6) at ``ETA``: a fibre at r strains by gamma + kappa x r."""
    K, M = np.zeros((2, len(ETA), 6, 6))
    for i, eta in enumerate(ETA):
        for (x, y), D, m in zip(*fibres(eta)):
            R = np.hstack([np.eye(3), [[0.0, 0.0, -y], [0.0, 0.0, x], [y, -x, 0.0]]])
            K[i] += R.T @ D @ R
            M[i] += m * R.T @ R
        K[i] = 0.5 * (K[i] + K[i].T)
    return K, M


def axis_tables():
    """The reference axis (with prebend, sweep and a root 2 m from the rotor axis) and the twist, each on its grid."""
    g = np.linspace(0.0, 1.0, 9)
    axis = {"x": -2.5 * g ** 2, "y": 0.8 * g ** 3, "z": 2.0 + LENGTH * g}
    gt = np.array([0.0, 0.2, 0.5, 0.8, 1.0])
    return g, axis, gt, np.array([14.0, 9.0, 4.0, 0.5, -1.0])


def write_windio(path: Path) -> Path:
    """The windIO 2.0 fields of the blade, as a turbine file (JSON is YAML)."""
    K, _ = matrices()
    stiffness = {"grid": ETA.tolist(),
                 **{f"K{i + 1}{j + 1}": K[:, i, j].tolist() for i in range(6) for j in range(i, 6)}}
    rows = []
    for eta in ETA:
        r, _, m = fibres(eta)
        x, y = r.T
        rows.append((m.sum(), m @ x / m.sum(), m @ y / m.sum(), m @ y ** 2, m @ x ** 2, m @ (x ** 2 + y ** 2),
                     m @ (x * y)))
    names = ("mass", "cm_x", "cm_y", "i_edge", "i_flap", "i_plr", "i_cp")
    inertia = {"grid": ETA.tolist(), **{k: list(map(float, v)) for k, v in zip(names, zip(*rows))}}
    g, axis, gt, twist = axis_tables()
    blade = {"reference_axis": {a: {"grid": g.tolist(), "values": v.tolist()} for a, v in axis.items()},
             "outer_shape": {"twist": {"grid": gt.tolist(), "values": twist.tolist()}},
             "structure": {"elastic_properties": {"stiffness_matrix": stiffness, "inertia_matrix": inertia}}}
    path.write_text(json.dumps({"name": NAME, "components": {"blade": blade}}))
    return path


def write_deck(path: Path) -> Path:
    """The same blade as a BeamDyn deck in OpenFAST 4's format: ``path`` and ``<stem>_blade.dat`` beside it."""
    K, M = matrices()
    g, axis, gt, twist = axis_tables()
    s = np.linspace(0.0, 1.0, KEY_POINTS)
    points = np.column_stack([np.interp(s, g, axis[a]) - axis[a][0] for a in "xyz"] + [np.interp(s, gt, twist)])

    def row(values):
        return "   ".join(f"{v:.17E}" for v in values)

    text = ["---- BEAMDYN INPUT FILE ----", NAME, "---- SIMULATION CONTROL ----", "False  Echo", "False  QuasiStaticInit",
            "0.0  rhoinf", "2  quadrature", "2  refine", '"DEFAULT"  n_fact', '"DEFAULT"  DTBeam',
            '"DEFAULT"  load_retries', '"DEFAULT"  NRMax', '"DEFAULT"  stop_tol', '"DEFAULT"  tngt_stf_fd',
            '"DEFAULT"  tngt_stf_comp', '"DEFAULT"  tngt_stf_pert', '"DEFAULT"  tngt_stf_difftol', "True  RotStates",
            "---- GEOMETRY PARAMETER ----", "1  member_total", f"{KEY_POINTS}  kp_total", f"1  {KEY_POINTS}",
            "kp_xr  kp_yr  kp_zr  initial_twist", "(m)  (m)  (m)  (deg)", *map(row, points),
            "---- MESH PARAMETER ----", "10  order_elem", "---- MATERIAL PARAMETER ----",
            f'"{path.stem}_blade.dat"  BldFile', "---- PITCH ACTUATOR PARAMETERS ----", "False  UsePitchAct", "200  PitchJ",
            "2E+07  PitchK", "5E+05  PitchC", "---- OUTPUTS ----", "False  SumPrint", '"ES16.8E2"  OutFmt', "0  NNodeOuts",
            "1  OutNd", "OutList", '"TipTDxr, TipTDyr, TipTDzr"', '"TipRDxr, TipRDyr, TipRDzr"', "END of OutList", "----"]
    path.write_text("\n".join(text) + "\n")
    blade = ["---- BEAMDYN INDIVIDUAL BLADE INPUT FILE ----", NAME, "---- Blade Parameters ----",
             f"{len(ETA)}  station_total", "1  damp_type", "---- Damping Coefficient ----",
             "mu1  mu2  mu3  mu4  mu5  mu6", "(-)  (-)  (-)  (-)  (-)  (-)", "0.001  0.001  0.001  0.0014  0.0022  0.0022",
             "---- DISTRIBUTED PROPERTIES ----"]
    for eta, k, m in zip(ETA, K, M):
        blade += [f"  {eta:.6f}", *map(row, k), "", *map(row, m), ""]
    path.with_name(path.stem + "_blade.dat").write_text("\n".join(blade) + "\n")
    return path
