# anisotropic_section_model/taper_stiffness.py
"""How a taper changes a section's stiffness, from how it changes the flexibility (R9 section 3.11), for thin walls and
for 2D meshes alike."""

from __future__ import annotations

import numpy as np
import numpy.typing as npt

__all__ = ["stiffness_change", "stiffness_change_rate"]


def stiffness_change(K0: npt.NDArray[np.float64], F1: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The change of the section stiffness ``K0`` for a first-order change ``F1`` of its flexibility: ``-K0 F1 K0``, and
    the second-order term that completes its square (R9.19). Engine frame."""
    return _completed(K0, -K0 @ F1 @ K0)


def _completed(K0: npt.NDArray[np.float64], K1: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    K = np.array(K1)
    C = K1[:3, 3:]
    K[3:, 3:] += C.T @ np.linalg.solve(K0[:3, :3], C)
    return 0.5 * (K + K.T)


def stiffness_change_rate(K0: npt.NDArray[np.float64], F1: npt.NDArray[np.float64], dK0: npt.NDArray[np.float64],
                          dF1: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The derivative of ``stiffness_change`` for those of its two matrices, by a complex step (exact)."""
    h = 1e-30
    return np.asarray(stiffness_change(K0 + 1j * h * dK0, F1 + 1j * h * dF1).imag / h, dtype=np.float64)
