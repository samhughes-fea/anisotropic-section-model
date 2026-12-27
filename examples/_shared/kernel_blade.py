"""Laminates laid from the outer mould line on the geometry kernel's shell mesh.

The kernel puts the skin nodes on the skin's mid-surface, half its skin thickness
inside the outer mould line, and stacks a spar cap on the skin. A design whose skin
laminates differ from region to region (a sandwich panel here, a thick cap there,
a PreComp sector elsewhere) is laid in the mould from that mould line inward. These
helpers give each kernel element one laminate, chosen by the caller, and the offset
that puts its outer face on the mould line, for ``BladeBuilder.from_shell_mesh(...)
.build_pcomp``. The nodes never move.
"""

from __future__ import annotations

from typing import Callable

from laminate_constitutive_model import Laminate
from shell_fem import PcompAssignment


def mould_line_assignments(shell_mesh, laminate_for: Callable[[int], Laminate]):
    """One ``PcompAssignment`` per kernel element.

    ``laminate_for(i)`` is the whole wall of kernel element ``i``, plies from the
    inside out (along the element normal, which points out of the section on the
    skin). A skin element's stack is offset so its outer face lies on the mould line,
    ``t_skin / 2`` outside the nodes, where ``t_skin`` is the kernel's skin layer
    thickness there. Webs, ribs and the tip closure stay centred on their nodes.
    """
    out = []
    for i in range(len(shell_mesh.elements)):
        lam = laminate_for(i)
        t = float(lam.thickness)
        offset = 0.0
        if shell_mesh.surface[i] == "skin":
            t_skin = float(shell_mesh.layer_thicknesses[i][-1])  # the skin is the outermost layer
            # nodes sit (t - t_skin) / 2 above the stack's mid-plane, in units of t
            offset = 0.5 * (t - t_skin) / t
        out.append(PcompAssignment(tuple(lam.plies), offset, lam.name))
    return out


def side(region: str) -> str:
    """``"ss"`` or ``"ps"`` for a kernel region name on the suction or pressure surface, else ``""``."""
    if "suction" in region:
        return "ss"
    if "pressure" in region:
        return "ps"
    return ""
