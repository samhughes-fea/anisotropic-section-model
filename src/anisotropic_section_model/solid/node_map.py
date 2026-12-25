# anisotropic_section_model/solid/node_map.py
"""The unknowns of a section and the nodal field they make.

The section solver works with two vectors. The *full* one holds three displacement
components ``(g_x, g_y, g_z)`` at every node; the strain operators, the mass and every
integral over the section are written on it. The *free* one holds the independent unknowns
the systems are solved for, and ``full = T @ free``. Everything the solver needs to know
about how the two relate is a ``NodeMap``, which the section's mesh supplies
(``SectionMesh.node_map``). Code past the solver takes no other view of the unknowns, so a
section discretised in another way, with other unknowns than three per node, needs only its
own map.

See Also
--------
docs/d/D1_architecture.md
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp


@dataclass(frozen=True)
class NodeMap:
    """How the free unknowns of a section make its full nodal field.

    Attributes
    ----------
    T : sparse (n_full, n_free)
        ``full = T @ free``.
    axial, in_plane : ndarray of int
        The free unknowns that move the section along the beam and those that move it in its
        own plane. Together they are all of them.
    rows : ndarray of int, optional
        The full rows that hold each free unknown itself, when there are such rows.
    left : sparse (n_free, n_full), optional
        A left inverse of ``T``, for a map with no such rows. One of the two is needed.
    index : dict
        Free node number of each node that is free (empty for a map without free nodes).
    """

    T: sp.csr_matrix
    axial: npt.NDArray[np.int64]
    in_plane: npt.NDArray[np.int64]
    rows: Optional[npt.NDArray[np.int64]] = None
    left: Optional[sp.csr_matrix] = None
    index: Dict[int, int] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if (self.rows is None) == (self.left is None):
            raise ValueError("a NodeMap needs its free rows or a left inverse of T, and not both")

    @property
    def n_full(self) -> int:
        """Length of the full nodal field."""
        return int(self.T.shape[0])

    @property
    def n_free(self) -> int:
        """Number of free unknowns."""
        return int(self.T.shape[1])

    def restrict(self, full: npt.NDArray[Any]) -> npt.NDArray[Any]:
        """The free unknowns of ``full`` (n_full,) or (n_full, m), a field that ``T`` can make."""
        if self.rows is not None:
            return full[self.rows]
        return np.asarray(self.left @ full)


def nodal_map(used: npt.NDArray[np.bool_], ties: Dict[int, List[Tuple[int, float]]]) -> NodeMap:
    """The map of a 2D mesh: three unknowns per free node, ``used`` marking the nodes that
    elements or ties stand on. A tied node (``ties``) takes the
    weighted sum of its masters' and an unused one stays at zero."""
    n_nodes = int(used.size)
    free: Sequence[int] = [i for i in range(n_nodes) if used[i] and i not in ties]
    index = {node: k for k, node in enumerate(free)}
    rows, cols, vals = [], [], []
    for node in range(n_nodes):
        if node in ties:
            pairs = [(index[m], w) for m, w in ties[node]]
        elif used[node]:
            pairs = [(index[node], 1.0)]
        else:
            continue
        for k, w in pairs:
            for c in range(3):
                rows.append(3 * node + c)
                cols.append(3 * k + c)
                vals.append(w)
    n_free = 3 * len(free)
    j = np.arange(n_free)
    own = (3 * np.array(free, dtype=np.int64)[:, None] + np.arange(3)[None, :]).ravel()
    return NodeMap(sp.csr_matrix((vals, (rows, cols)), shape=(3 * n_nodes, n_free)), axial=j[j % 3 == 0],
                   in_plane=j[j % 3 != 0], rows=own, index=index)
