"""One thin-walled body drawn on two sets of reference lines has one set of distortional modes (D6 GB-025, R5 section 3.1).

Equations and numerics: the walls' laminates sit on their lines or beside them, with ``junctions="faces"`` so that the
walls end at the same places. The reference is the same section with its lines on the mid-planes.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.thin_walled import gbt_taper, MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes, free_planes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _engine_gbt_section_derivative,
                                                                     _engine_section_derivative)

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
SKIN, WEB = 0.012, 0.008
#: outer corners of the skins' middle lines, a web in the box, and walls ``(start, end, laminate)``
SHAPES = {"box": ({1: (-0.3, 0.0), 2: (0.05, 0.0), 3: (0.3, 0.0), 4: (0.3, 0.4), 5: (0.05, 0.4), 6: (-0.3, 0.4)},
                  [(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 5, 1), (5, 6, 1), (6, 1, 1), (2, 5, 2)]),
          "z": ({1: (-0.3, 0.0), 2: (0.0, 0.0), 3: (0.0, 0.4), 4: (0.3, 0.4)}, [(1, 2, 1), (2, 3, 1), (3, 4, 1)])}


def _drawn(shape, off, angles=(20.0, 20.0, 20.0), skin=SKIN, theory="kirchhoff", n_sub=1, size=1.0):
    """The section with its skins' lines ``off`` thicknesses from their mid-planes, along each wall's normal."""
    points, walls = SHAPES[shape]
    points = {k: size * np.array(p) for k, p in points.items()}
    walls = [MidlineWall(i + 1, *w) for i, w in enumerate(walls)]
    middle = MidlineGeometry({k: tuple(p) for k, p in points.items()}, walls)
    moved = {}
    for k, p in points.items():
        met = [w for w in walls if k in (w.start, w.end) and w.laminate_id == 1]
        rows = [middle.normal(w) for w in met]
        rhs = [n @ p - off * skin for n in rows]
        rows, rhs = rows + [middle.tangent(met[0])], rhs + [middle.tangent(met[0]) @ p]      # an end, or a straight joint
        use = [0, 1] if len(met) == 2 and abs(rows[0] @ rows[1]) < 0.99 else [0, len(rows) - 1]
        moved[k] = tuple(np.linalg.solve(np.array(rows)[use], np.array(rhs)[use]))
    laminates = {1: WallLaminate([make_ply(CARBON, skin / len(angles), a) for a in angles], offset=off * skin),
                 2: WallLaminate([make_ply(CARBON, WEB, 20.0)])}
    analysis = ThinWalledSectionAnalysis(MidlineGeometry(moved, walls), laminates, hoop="restrained", n_sub=n_sub, junctions="faces")
    return CrossSectionModes(analysis, theory)


@pytest.mark.parametrize("theory", ["kirchhoff", "mindlin"])
@pytest.mark.parametrize("off", [0.5, -0.5])
@pytest.mark.parametrize("shape, angles", [("box", (20.0, 20.0, 20.0)), ("z", (10.0, -60.0, 30.0))])
def test_modes_do_not_depend_on_the_lines(shape, angles, off, theory):
    """Round-off only. Released to 0.25.0: the local modes' eigenvalues were 0.3 times those of the mid-planes."""
    lines, middle = (_drawn(shape, o, angles, theory=theory) for o in (off, 0.0))
    np.testing.assert_allclose(lines.eigenvalues[:4], middle.eigenvalues[:4], rtol=1e-8)
    A, B = lines.frame_matrices(3), middle.frame_matrices(3)
    for name in "CDB":
        np.testing.assert_allclose(np.abs(A[name]), np.abs(B[name]), atol=1e-7 * np.abs(B[name]).max())       # each mode's sign is free


def test_a_wall_bends_about_its_own_planes():
    """``free_planes`` follow the line, and no layer of a mode's wall carries a hoop force or a shear flow for being off it."""
    for angles in ((20.0, 20.0, 20.0), (10.0, -60.0, 30.0)):
        at, on = (_drawn("z", o, angles) for o in (0.5, 0.0))
        moved = np.subtract(at._planes[1], on._planes[1])
        np.testing.assert_allclose(moved, 0.5 * SKIN, rtol=1e-9)
        assert at._planes[1] == free_planes(at.analysis.laminates[1], at._laws[1])
        X, A, B = at._modes[1][:, :3], at.analysis.laminates[1].A(), at.analysis.laminates[1].B()
        for e, f, _, lid in at._gauss():
            q, K = X[at._element_dofs(e)], at._laws[lid]
            shear = K[1, 1] * (f["u_s"] + f["v"]) @ q - K[1, 4] * (f["w_s"] + f["th"]) @ q
            assert np.abs(shear).max() < 1e-9 * K[1, 1] * SKIN * np.abs(f["w_s"] @ q).max() + 1e-3
        ends = [at._fields(at._elements[0], xi) for xi in (0.0, 1.0)]
        q = X[at._element_dofs(at._elements[0])]
        stretch, turn = ((ends[1][k] - ends[0][k]) @ q for k in ("v", "th"))
        np.testing.assert_allclose(A[1, 1] * stretch, B[1, 1] * turn, atol=1e-9 * np.abs(B[1, 1] * turn).max())


def _mode_energy(K, p, m, rate):
    """The stiffness of the modes alone, for ``(a'', a', a) = (-rate^2, rate, 1)``, every beam strain free and ``b = 0``."""
    o = 6 + 2 * p
    T = np.zeros((len(K), 6 + m))
    T[:6, :6] = np.eye(6)
    for i, c in enumerate((-rate**2, rate, 1.0)):
        T[o + i * m:o + (i + 1) * m, 6:] = c * np.eye(m)
    A = T.T @ K @ T
    return A[6:, 6:] - A[6:, :6] @ np.linalg.solve(A[:6, :6], A[:6, 6:])


@pytest.mark.parametrize("shape, thinner, narrower, close", [("box", 0.5, 0.0, 1e-3), ("box", 0.0, 0.1, 5e-3), ("z", 0.5, 0.0, 1e-3)])
def test_modes_of_a_tapered_section_do_not_depend_on_the_lines(shape, thinner, narrower, close):
    """Skins that thin out, or a section that narrows, along the beam: the modes' stiffness on two sets of lines."""
    m, step, found = 2, 0.05, []
    for off in (0.5, 0.0):
        five = [_drawn(shape, off, skin=SKIN * (1.0 - thinner * k * step), size=1.0 - narrower * k * step) for k in range(-2, 3)]
        K, p = TaperedCrossSectionModes(five, step).stiffness(m), five[2].n_warping(0)
        slow, fast = (_mode_energy(K, p, m, rate) for rate in (3.0, 15.0))
        found.append(np.r_[np.abs(slow[np.triu_indices(m)]), np.abs(fast[np.triu_indices(m)])])
    np.testing.assert_allclose(found[0], found[1], rtol=close, atol=close * found[1].max())


def test_a_tapered_section_keeps_what_it_worked_out(monkeypatch):
    """Asking again for a point's fields changes no bit of the matrices and used to take most of the time (#617)."""
    five = [_drawn("box", 0.5, skin=SKIN * (1.0 - 0.025 * k), size=1.0 - 0.005 * k) for k in range(-2, 3)]
    for s in five:
        s.stiffness(2)                      # what a station keeps of its own section is not counted
    calls = []

    def counted(self, e, xi, fields=CrossSectionModes._fields):
        calls.append(xi)
        return fields(self, e, xi)

    monkeypatch.setattr(CrossSectionModes, "_fields", counted)
    kept, n = TaperedCrossSectionModes(five, 0.05).stiffness(2), len(calls)

    class Forgets(dict):
        def __contains__(self, key):
            return False

    for cls, store in ((gbt_taper._Station, "_known"), (gbt_taper._Change, "_tilts")):
        monkeypatch.setattr(cls, "__setattr__", lambda self, name, value, store=store: object.__setattr__(
            self, name, Forgets() if name == store else value))
    np.testing.assert_array_equal(TaperedCrossSectionModes(five, 0.05).stiffness(2), kept)
    assert n < 0.2 * (len(calls) - n)


@pytest.mark.parametrize("theory", ["kirchhoff", "mindlin"])
@pytest.mark.parametrize("kind, h", [("thickness", 2e-6), ("angle", 0.01)])
def test_layup_derivative_where_the_planes_move(kind, h, theory):
    """An unsymmetric skin beside its line: its planes move with a ply, and so do the constraints on the modes."""
    parameter, m = LayupParameter(1, 0, kind), 3

    def section(s):
        plies = [(0.004, 20.0), (0.005, -35.0)]
        plies[0] = (0.004 + s, 20.0) if kind == "thickness" else (0.004, 20.0 + s)
        points, walls = SHAPES["box"]
        laminates = {1: WallLaminate([make_ply(CARBON, *q) for q in plies], offset=0.004),
                     2: WallLaminate([make_ply(CARBON, WEB, 20.0)])}
        return CrossSectionModes(ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(i + 1, *w) for i, w in enumerate(walls)]),
                                                           laminates, hoop="restrained"), theory)

    base = section(0.0)
    p, o = base.n_warping(0), 6 + 2 * base.n_warping(0)
    T = np.zeros((o + 3 * m, 6 + p + m))                                       # b' = r b, a'' = -r^2 a, a' = r a
    T[:6, :6], T[6:6 + p, 6:6 + p], T[6 + p:o, 6:6 + p] = np.eye(6), 5.0 * np.eye(p), np.eye(p)
    for i, c in enumerate((-25.0, 5.0, 1.0)):
        T[o + i * m:o + (i + 1) * m, 6 + p:] = c * np.eye(m)
    U = np.zeros((6 + p + 2 * m, 6 + p + m))
    U[:6 + p + m], U[6 + p + m:, 6 + p:] = np.eye(6 + p + m), 5.0 * np.eye(m)

    def beam(A):
        """What the beam strains see, whatever basis the modes are given in."""
        return A[:6, :6] - A[:6, 6:] @ np.linalg.solve(A[6:, 6:], A[6:, :6])

    dK, dM, _ = _engine_gbt_section_derivative(base, _engine_section_derivative(base.analysis, parameter), m, 0)
    sections = [section(s * h) for s in (-2, -1, 1, 2)]
    for V, value, rate, rebuilt in ((T, base.stiffness(m), dK, [s.stiffness(m) for s in sections]),
                                    (U, base.mass(m), dM, [s.mass(m) for s in sections])):
        A = V.T @ value @ V
        W = V @ np.vstack([np.eye(6), -np.linalg.solve(A[6:, 6:], A[6:, :6])])
        v = [beam(V.T @ r @ V) for r in rebuilt]
        fd = (v[0] - 8.0 * v[1] + 8.0 * v[2] - v[3]) / (12.0 * h)
        size = np.sqrt(np.outer(np.diag(beam(A)), np.diag(beam(A))))
        np.testing.assert_allclose(W.T @ rate @ W / size, fd / size, atol=1e-7 * np.abs(fd / size).max())
