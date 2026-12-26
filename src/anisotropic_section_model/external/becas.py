"""Read and write BECAS's 2D input files (``N2D.in``, ``E2D.in``, ``EMAT.in``, ``MATPROPS.in``)
as ASM ``SectionMesh`` objects, and read BECAS's stiffness output.

This is our own reader and writer of BECAS's documented file formats (BECAS user guide,
section "Input"), and a runner that calls a local BECAS through our MATLAB/Octave driver
``run_becas.m``; no BECAS code is used or copied. BECAS itself is licensed and is never
part of this repository: point ``BECAS_HOME`` at a local copy to run the cases that need it.

It is ASM's adapter for local verification against BECAS on the same mesh, under the shared
standard's external-codes rule: optional (nothing in the solver imports it), the program
found and never bundled, its version returned with every result, and a run that times out
killed with every process it started. Orchestrators import it rather than copying it.

Formats
-------
- ``N2D.in``: ``node, x, y`` per row.
- ``E2D.in``: ``element, n1 .. n8`` per row; Q4 rows have zeros in ``n5 .. n8``. Corners
  first, then the mid-side nodes, ``n(4 + k)`` between corners ``k`` and ``k + 1`` (as ASM).
- ``EMAT.in``: ``element, material, fibre angle, fibre plane angle`` (degrees).
- ``MATPROPS.in``: ``E1 E2 E3 G12 G13 G23 nu12 nu13 nu23 rho`` per material, row ``i`` being
  material ``i``.

- ``FAILMAT.in`` (optional): per material ``flag, st1 st2 st3, t12 t13 t23, sc1 sc2 sc3``,
  strengths in BECAS's material axes (``write_failmat``; flag 3 is Tsai-Wu).

Stresses
--------
With loads, the driver writes BECAS's stresses at the element centres (a point value at the
natural centre ``(0, 0)``, not a Gauss average) in section axes, order ``[xx, yy, xy, xz, yz, zz]``
(``z`` the beam), and in material axes, order ``[11, 22, 12, 13, 23, 33]`` with ``1`` the fibre,
``2`` the wall direction and ``3`` the wall normal, and its failure index there
(``read_becas_stresses``). For Tsai-Wu (flag 3) the index is the failure function ``A + B``
(failure at one) with the normalised interaction ``-1/2``, and ``FAILMAT.in``'s strength columns
pair with material ``1, 2, 3`` (``12, 13, 23`` for the shears) as written. ``STRESS_FROM_ASM``
takes ASM's Voigt order ``[xx, yy, zz, yz, xz, xy]`` (beam ``x``) to BECAS's section order and
``MATERIAL_STRESS_FROM_ASM`` ASM's material order ``[11, 22, 33, 23, 13, 12]`` (``1`` the fibre,
``2`` the wall direction ``s``, ``3`` the normal ``n``) to BECAS's material order.

Axes and angles
---------------
BECAS's beam axis is ``z`` and its section axes are ``(x, y)``; ASM's beam axis is ``x``
and its section axes ``(y, z)``, so BECAS ``(x, y)`` is ASM ``(y, z)`` unchanged. With both
angles zero, BECAS's material axes are ``1 = z`` (beam), ``2 = x``, ``3 = y``, which is ASM's
``theta = alpha = 0`` (``e1 = beam``, ``e2 = s = y``, ``e3 = n = z``). The fibre plane angle
turns the wall direction about the beam axis from ``x`` toward ``y``, ASM's ``alpha``; the
fibre angle turns the fibre in that plane from the beam axis toward the wall direction,
ASM's ``theta``. ``THETA_SIGN`` and ``ALPHA_SIGN`` hold the signs; they are fixed by the
data, not chosen: ``run.py`` checks them on BECAS's composite pipe (W3) and three-cell (T2)
meshes, whose couplings change sign if either is wrong.
"""

from __future__ import annotations

import os
import re
import shutil
import signal
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from anisotropic_section_model.solid import SectionMesh, SolidMaterial
from anisotropic_section_model.solid.material import AnySolidMaterial
from anisotropic_section_model.solid.elements import quadrature, shape

THETA_SIGN = 1.0
ALPHA_SIGN = 1.0

#: ASM Voigt ``[xx, yy, zz, yz, xz, xy]`` (beam ``x``) -> BECAS ``[xx, yy, xy, xz, yz, zz]`` (beam ``z``)
STRESS_FROM_ASM = (1, 2, 3, 5, 4, 0)
#: ASM material ``[11, 22, 33, 23, 13, 12]`` -> BECAS material ``[11, 22, 12, 13, 23, 33]`` (``1`` the fibre in both)
MATERIAL_STRESS_FROM_ASM = (0, 1, 5, 4, 3, 2)
#: BECAS's ``FAILMAT.in`` strength columns in ASM's material axes: the same ``1, 2, 3`` (read from
#: BECAS_TsaiWu and BECAS's stress_validation example, whose first tensile strength is the fibre's)
FAILMAT_AXES = ("1", "2", "3")


def _rows(path: Path) -> List[List[float]]:
    out = []
    for line in Path(path).read_text().splitlines():
        line = line.strip()
        if line and not line.startswith(("%", "#")):
            out.append([float(v) for v in line.split()])
    return out


def _ccw(mesh_nodes: np.ndarray, conn: List[int], kind: str) -> List[int]:
    """The element's nodes counter-clockwise (BECAS accepts either orientation; ASM needs
    a positive Jacobian). Reversing keeps corner ``k`` / mid-side ``k`` pairing."""
    X = mesh_nodes[conn]
    _, dN = shape(kind, *quadrature(kind)[0][0])
    if np.linalg.det(dN @ X) > 0.0:
        return conn
    if kind == "Q4":
        return [conn[0], conn[3], conn[2], conn[1]]
    c, m = conn[:4], conn[4:]
    return [c[0], c[3], c[2], c[1], m[3], m[2], m[1], m[0]]


def read_becas(folder, theta_sign: Optional[float] = None, alpha_sign: Optional[float] = None) -> SectionMesh:
    """The BECAS input in ``folder`` as an ASM ``SectionMesh``."""
    ts = THETA_SIGN if theta_sign is None else theta_sign
    as_ = ALPHA_SIGN if alpha_sign is None else alpha_sign
    folder = Path(folder)
    nrows = _rows(folder / "N2D.in")
    index = {int(r[0]): i for i, r in enumerate(nrows)}
    nodes = np.array([[r[1], r[2]] for r in nrows])
    emat = {int(r[0]): (int(r[1]), r[2], r[3]) for r in _rows(folder / "EMAT.in")}
    props = _rows(folder / "MATPROPS.in")
    materials: Dict[int, AnySolidMaterial] = {i + 1: SolidMaterial(*p[:10]) for i, p in enumerate(props)}
    elements: List[np.ndarray] = []
    kinds: List[str] = []
    mids: List[int] = []
    theta: List[float] = []
    alpha: List[float] = []
    labels: List[int] = []
    for r in _rows(folder / "E2D.in"):
        label = int(r[0])
        ids = [int(v) for v in r[1:] if int(v) != 0]
        kind = {4: "Q4", 8: "Q8", 6: "T6"}[len(ids)]
        conn = _ccw(nodes, [index[i] for i in ids], kind)
        m, fib, plane = emat[label]
        elements.append(np.asarray(conn, dtype=np.int64))
        kinds.append(kind)
        mids.append(m)
        theta.append(ts * fib)
        alpha.append(as_ * plane)
        labels.append(label)
    used = {m: materials[m] for m in set(mids)}
    mesh = SectionMesh(nodes, elements, kinds, mids, theta, alpha, used)
    mesh.becas_labels = labels  # type: ignore[attr-defined]
    return mesh


def write_becas(mesh: SectionMesh, folder, theta_sign: Optional[float] = None, alpha_sign: Optional[float] = None) -> Path:
    """Write ``mesh`` as BECAS input in ``folder`` (created). Materials are numbered in the
    order of their ASM ids; nodes and elements from 1.

    BECAS's 2D input has no ties, so a mesh with ties (``mesh.ties``, as
    ``SectionMesh.from_thin_walled`` makes at butt joints and web feet) is refused: written
    without them, its tied walls would come apart in BECAS. Write a conforming mesh, such as
    one from ``solid.from_geometry.section_mesh_from_cut``, instead."""
    if mesh.ties:
        tied = sorted(int(n) for n in mesh.ties)
        shown = ", ".join(str(n) for n in tied[:10]) + (", ..." if len(tied) > 10 else "")
        raise ValueError(
            f"write_becas: the mesh ties {len(tied)} node(s) to others (0-based nodes {shown}), "
            "and BECAS's 2D input has no ties, so BECAS would solve the tied walls apart; "
            "write a conforming mesh (no SectionMesh.ties) instead")
    _refuse_beyond_becas(mesh)
    ts = THETA_SIGN if theta_sign is None else theta_sign
    as_ = ALPHA_SIGN if alpha_sign is None else alpha_sign
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    ids = sorted(mesh.materials)
    number = {m: i + 1 for i, m in enumerate(ids)}
    with open(folder / "N2D.in", "w") as f:
        for i, (y, z) in enumerate(mesh.nodes):
            f.write(f"{i + 1:d} {y:.17g} {z:.17g}\n")
    with open(folder / "E2D.in", "w") as f:
        for e, conn in enumerate(mesh.elements):
            if mesh.kinds[e] == "T6":
                raise ValueError("BECAS's 2D input takes Q4 and Q8 rows here; write T6 meshes as Q8")
            row = [int(n) + 1 for n in conn] + [0] * (8 - len(conn))
            f.write(f"{e + 1:d} " + " ".join(str(v) for v in row) + "\n")
    with open(folder / "EMAT.in", "w") as f:
        for e in range(len(mesh.elements)):
            # ASM's alpha = 90 +- 360 k describes the same wall; BECAS takes any angle
            f.write(f"{e + 1:d} {number[mesh.material_ids[e]]:d} "
                    f"{ts * mesh.theta[e]:.17g} {as_ * mesh.alpha[e]:.17g}\n")
    with open(folder / "MATPROPS.in", "w") as f:
        for m in ids:
            p = mesh.materials[m]
            assert isinstance(p, SolidMaterial)           # _refuse_beyond_becas
            vals = (p.E1, p.E2, p.E3, p.G12, p.G13, p.G23, p.nu12, p.nu13, p.nu23, p.rho if p.rho > 0 else 1.0)
            f.write(" ".join(f"{v:.17g}" for v in vals) + "\n")
    return folder


def _refuse_beyond_becas(mesh: SectionMesh) -> None:
    """BECAS's 2D input takes orthotropic constants and two angles per element."""
    general = sorted(m for m, mat in mesh.materials.items() if not isinstance(mat, SolidMaterial))
    if general:
        raise ValueError(f"write_becas: materials {general} are general anisotropic (GeneralSolidMaterial), "
                         "and BECAS's MATPROPS.in takes orthotropic constants only")
    if mesh.tilt is not None and any(mesh.tilt):
        raise ValueError("write_becas: the mesh tilts its plies out of the wall plane (SectionMesh.tilt), "
                         "and BECAS's EMAT.in takes two angles per element")


def write_failmat(mesh: SectionMesh, folder, strengths, flag: int = 3) -> Path:
    """Write ``FAILMAT.in`` in ``folder`` for ``mesh``'s materials (in ``write_becas``'s order).

    ``strengths`` maps each material id to a laminate-constitutive-model ``StrengthProperties3D``
    (or ``MaterialStrength``); every strength must be set (``Zt``, ``Zc``, ``S13`` and ``S23``
    included). ``flag`` is BECAS's criterion: 1 maximum strain, 2 maximum stress, 3 Tsai-Wu
    (whose interaction is BECAS's ``-1/2``, LCM's ``"tsai-wu"``), 4 Hashin.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    rows = []
    for m in sorted(mesh.materials):
        st = getattr(strengths[m], "strength", strengths[m])
        tens = {"1": st.Xt, "2": st.Yt, "3": st.Zt}
        comp = {"1": st.Xc, "2": st.Yc, "3": st.Zc}
        shear = {"12": st.S12, "13": st.S13, "23": st.S23, "21": st.S12, "31": st.S13, "32": st.S23}
        a, b, c = FAILMAT_AXES
        vals = ([tens[a], tens[b], tens[c]], [shear[a + b], shear[a + c], shear[b + c]], [comp[a], comp[b], comp[c]])
        if any(v is None for group in vals for v in group):
            raise ValueError(f"write_failmat: material {m} has an unset strength")
        rows.append(f"{int(flag):d} " + " ".join(f"{float(v):.17g}" for group in vals for v in group))
    (folder / "FAILMAT.in").write_text("\n".join(rows) + "\n")
    return folder


def write_loads(path, loads) -> Path:
    """Write section force vectors (one per row, BECAS's order ``[Vx, Vy, N, Mx, My, Mz]``) for
    the driver."""
    path = Path(path)
    path.write_text("".join(" ".join(f"{float(v):.17g}" for v in load) + "\n" for load in loads))
    return path


def read_becas_stresses(path) -> List[Dict[str, object]]:
    """Per load in a driver output: ``load``, ``global`` and ``material`` (element-centre
    stresses, ``(n_elements, 6)``, BECAS's order) and ``failure`` (the failure index per
    element, or ``None`` without ``FAILMAT.in``), in the orders of the module notes."""
    lines = Path(path).read_text().splitlines()
    out: List[Dict[str, object]] = []
    keys = {"StressGlobalElement": "global", "StressMaterialElement": "material", "FailureElement": "failure"}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if line.startswith("LOAD="):
            out.append({"load": [float(v) for v in lines[i + 1].split()], "failure": None})
            i += 2
            continue
        name = line.split("=", 1)[0]
        if name in keys and out:
            n = int(line.split("=", 1)[1].split()[0])
            block = np.array([[float(v) for v in row.split()] for row in lines[i + 1:i + 1 + n]])
            out[-1][keys[name]] = block[:, 0] if name == "FailureElement" else block
            i += 1 + n
            continue
        i += 1
    return out


def read_matrix_block(text: str, name: str) -> Optional[np.ndarray]:
    """The 6 x 6 block printed after a line ``name=`` (BECAS's ``BECASresults.txt`` and the
    ``becas_out.txt`` that ``run_becas.m`` writes)."""
    lines = text.splitlines()
    for i, line in enumerate(lines):
        if line.strip() == f"{name}=":
            rows: List[List[float]] = []
            for row in lines[i + 1:]:
                vals = row.split()
                if len(vals) != 6:
                    if rows:
                        break
                    continue
                rows.append([float(v) for v in vals])
                if len(rows) == 6:
                    return np.array(rows)
    return None


def read_value(text: str, name: str) -> Optional[float]:
    for line in text.splitlines():
        s = line.strip().replace(" ", "")
        if s.startswith(name + "="):
            try:
                return float(s.split("=", 1)[1].rstrip(";"))
            except ValueError:
                return None
    return None


def read_becas_results(path) -> Dict[str, object]:
    """``K`` and ``M`` (BECAS order; ``M`` None in files without it), shear and tension
    (elastic) centres from a BECAS results text file."""
    text = Path(path).read_text()
    K, M = read_matrix_block(text, "K"), read_matrix_block(text, "M")
    return dict(M=None if M is None else M.tolist(),
                K=None if K is None else K.tolist(),
                shear_centre=(read_value(text, "ShearX"), read_value(text, "ShearY")),
                tension_centre=(read_value(text, "ElasticX"), read_value(text, "ElasticY")))


def _fortran_float(v: str) -> float:
    """A Fortran real, including the exponent-without-``E`` form VABS prints for tiny
    values (``2.51-321``)."""
    try:
        return float(v)
    except ValueError:
        m = re.fullmatch(r"([+-]?\d*\.?\d+)([+-]\d+)", v)
        if m is None:
            raise
        return float(f"{m.group(1)}e{m.group(2)}")


def read_vabs_timoshenko(path) -> Optional[np.ndarray]:
    """VABS's Timoshenko 6 x 6 (``[F1, F2, F3, M1, M2, M3]``) from a ``.K`` output file."""
    lines = Path(path).read_text().splitlines()
    for i, line in enumerate(lines):
        if "Timoshenko Stiffness Matrix" in line:
            rows = []
            for row in lines[i + 1:]:
                vals = row.split()
                if len(vals) == 6:
                    try:
                        rows.append([_fortran_float(v) for v in vals])
                    except ValueError:
                        continue
                    if len(rows) == 6:
                        return np.array(rows)
    return None


def read_vabs_point(path, title: str) -> Optional[Tuple[float, float]]:
    """``(X2, X3)`` printed under the VABS heading containing ``title`` (e.g. "Shear Center")."""
    lines = Path(path).read_text().splitlines()
    for i, line in enumerate(lines):
        if title in line:
            vals = []
            for row in lines[i + 1:i + 8]:
                m = re.match(r"^\s*X\w+\s*=\s*(\S+)", row)
                if m:
                    vals.append(_fortran_float(m.group(1)))
                if len(vals) == 2:
                    return vals[0], vals[1]
    return None


def becas_home() -> Optional[Path]:
    """The local BECAS folder (env ``BECAS_HOME``), or ``None``."""
    p = os.environ.get("BECAS_HOME")
    return Path(p) if p and Path(p).is_dir() else None


DRIVER = Path(__file__).resolve().parent / "run_becas.m"
"""The MATLAB/Octave driver shipped with ASM. It runs BECAS on one input folder and writes ``read_becas_results`` text."""


def becas_runtime() -> Optional[str]:
    """MATLAB or Octave to run BECAS with: env ``BECAS_RUNTIME``, else the first on ``PATH``."""
    r = os.environ.get("BECAS_RUNTIME")
    if r:
        return r
    for exe in ("matlab", "octave-cli", "octave"):
        p = shutil.which(exe)
        if p:
            return p
    return None


def runtime_version(exe: str) -> str:
    """The runtime's own version line ("GNU Octave 11.3.0", "MATLAB 24.1..."), or ``""``."""
    name = Path(exe).name.lower()
    args = [exe, "-batch", "disp(['MATLAB ' version])"] if name.startswith("matlab") else [exe, "--version"]
    try:
        out = subprocess.run(args, capture_output=True, text=True, timeout=120, check=False).stdout
    except (OSError, subprocess.TimeoutExpired):
        return ""
    line = next((ln.strip() for ln in out.splitlines() if ln.strip()), "")
    # Octave prints "GNU Octave (x86_64-w64-mingw32) version 11.3.0" on some builds: take the
    # number after "version" where there is one, so the platform triple is never read as it
    m = re.search(r"(GNU Octave|MATLAB)\b.*?\bversion\s+([0-9][0-9.]*)", line, re.IGNORECASE)
    if m is None:
        m = re.search(r"(GNU Octave|MATLAB)[^0-9(]*([0-9][0-9A-Za-z.()\- ]*)", line)
    return f"{m.group(1)} {m.group(2).strip()}" if m else line


def becas_version() -> str:
    """BECAS's version: env ``BECAS_VERSION``, which the person running it sets from their copy.

    BECAS reports no version through the functions the driver calls, so it is not guessed.
    """
    return os.environ.get("BECAS_VERSION", "").strip()


def _run_process_group(args: Sequence[str], cwd: Path, timeout: float) -> subprocess.CompletedProcess:
    """Run ``args`` in its own process group; on timeout kill the whole group and re-raise."""
    group = ({"creationflags": getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)} if os.name == "nt"
             else {"start_new_session": True})
    with subprocess.Popen(list(args), cwd=str(cwd), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, **group) as process:
        try:
            stdout, stderr = process.communicate(timeout=timeout)
        except subprocess.TimeoutExpired:
            if os.name == "nt":
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(process.pid)], capture_output=True, check=False)
            else:
                try:
                    os.killpg(os.getpgid(process.pid), signal.SIGKILL)
                except (ProcessLookupError, PermissionError):
                    process.kill()
            process.communicate()
            raise
    return subprocess.CompletedProcess(process.args, process.returncode, stdout, stderr)


def run_becas(folder, out, timeout: float = 3600.0, loads=None) -> Dict[str, object]:
    """Run a local BECAS (``BECAS_HOME``) on the 2D input in ``folder`` and read its results.

    ``out`` is the text file the driver writes. Returns :func:`read_becas_results`'s dict plus
    ``seconds``, ``runtime`` (the runtime's version line), ``program`` and ``program_version``.
    With ``loads`` (section force vectors, BECAS's order) it adds ``stresses``,
    :func:`read_becas_stresses` of the run (failure indices if ``folder`` holds a ``FAILMAT.in``).
    Raises ``RuntimeError`` without BECAS or a runtime, ``CalledProcessError`` if the run fails.
    """
    home, exe = becas_home(), becas_runtime()
    if home is None or exe is None:
        raise RuntimeError("BECAS needs BECAS_HOME and MATLAB or Octave")
    folder, out = Path(folder).resolve(), Path(out).resolve()
    src = (home / "src" / "matlab").as_posix()
    if loads is not None:
        loads_file = write_loads(out.with_name(out.stem + "_loads.txt"), loads)
        call = f"run_becas('{src}', '{folder.as_posix()}', '{out.as_posix()}', '{loads_file.as_posix()}')"
    else:
        call = f"run_becas('{src}', '{folder.as_posix()}', '{out.as_posix()}')"
    driver_dir = DRIVER.parent.as_posix()
    if Path(exe).name.lower().startswith("matlab"):
        cmd = [exe, "-batch", f"addpath('{driver_dir}'); {call}"]
    else:
        cmd = [exe, "--no-gui", "--quiet", "--eval", f"addpath('{driver_dir}'); {call}"]
    start = time.perf_counter()
    completed = _run_process_group(cmd, DRIVER.parent, timeout)
    if completed.returncode != 0:
        raise subprocess.CalledProcessError(completed.returncode, cmd, completed.stdout, completed.stderr)
    res = read_becas_results(out)
    if loads is not None:
        res["stresses"] = read_becas_stresses(out)
    res.update(seconds=time.perf_counter() - start, runtime=runtime_version(exe),
               program="BECAS", program_version=becas_version())
    return res


__all__: Sequence[str] = ("THETA_SIGN", "ALPHA_SIGN", "STRESS_FROM_ASM", "MATERIAL_STRESS_FROM_ASM", "FAILMAT_AXES", "read_becas", "write_becas",
                          "write_failmat", "write_loads", "read_becas_stresses", "read_becas_results",
                          "read_vabs_timoshenko", "read_vabs_point", "becas_home", "becas_runtime",
                          "becas_version", "runtime_version", "run_becas", "DRIVER")
